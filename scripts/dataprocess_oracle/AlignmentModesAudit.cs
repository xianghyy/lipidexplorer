using System.Text.Json;
using CompMs.Common.Enum;
using CompMs.Common.Parser;
using CompMs.MsdialCore.Algorithm;
using CompMs.MsdialCore.Algorithm.Annotation;
using CompMs.MsdialCore.DataObj;
using CompMs.MsdialCore.MSDec;
using CompMs.MsdialLcMsApi.Algorithm;
using CompMs.MsdialLcMsApi.Algorithm.Alignment;
using CompMs.MsdialLcMsApi.DataObj;
using CompMs.MsdialLcmsApi.Parameter;

// Controlled input-pair oracle using deployed algorithms. Optional MultiCe
// invokes the archived wrapper; input CE adaptation must be explicit because
// the old mzML provider leaves RawSpectrum collision energy at zero.
internal static class AlignmentModesAudit {
    public static async Task Run(string[] args) {
        var profile=args[1]=="profile";
        var acquisition=profile?AcquisitionType.DDA:Enum.Parse<AcquisitionType>(args[1],true);
        var output=Path.GetFullPath(args[4]);
        var param=new MsdialLcmsParameter {
            IonMode=IonMode.Positive, MSDataType=profile?MSDataType.Profile:MSDataType.Centroid,
            MS2DataType=profile?MSDataType.Profile:MSDataType.Centroid,
            SmoothingLevel=3,MinimumAmplitude=1000,MinimumDatapoints=3,MassSliceWidth=.05f,
            RetentionTimeBegin=0,RetentionTimeEnd=5,MassRangeBegin=490,MassRangeEnd=510,
            Ms2MassRangeBegin=50,Ms2MassRangeEnd=1500,CentroidMs1Tolerance=.01f,CentroidMs2Tolerance=.025f,
            MaxChargeNumber=2,NumThreads=1,RemoveAfterPrecursor=true,KeptIsotopeRange=5f,
            RetentionTimeAlignmentTolerance=.1f,Ms1AlignmentTolerance=.015f,
            RetentionTimeAlignmentFactor=.5f,Ms1AlignmentFactor=.5f,
            AlignmentReferenceFileID=0,PeakCountFilter=0,NPercentDetectedInOneGroup=0,
            IsForceInsertForGapFilling=true,
        };
        var iupac=IupacResourceParser.GetIUPACDatabase();
        bool multiCe=false;string ceSource="provider";string? mspPath=null;
        string[]? sampleTypes=null;string[]? sampleClasses=null;
        if(args.Length>5) {
            using var method=JsonDocument.Parse(File.ReadAllText(args[5]));
            foreach(var p in method.RootElement.EnumerateObject()) {
                if(p.Name=="MultiCe") {multiCe=p.Value.GetBoolean();continue;}
                if(p.Name=="CollisionEnergySource") {ceSource=p.Value.GetString()!;continue;}
                if(p.Name=="MspPath") {mspPath=p.Value.GetString();continue;}
                if(p.Name=="SampleTypes") {sampleTypes=p.Value.EnumerateArray().Select(v=>v.GetString()!).ToArray();continue;}
                if(p.Name=="SampleClasses") {sampleClasses=p.Value.EnumerateArray().Select(v=>v.GetString()!).ToArray();continue;}
                var property=param.GetType().GetProperty(p.Name) ?? throw new ArgumentException(p.Name);
                property.SetValue(param,property.PropertyType.IsEnum?Enum.Parse(property.PropertyType,p.Value.GetString()!):JsonSerializer.Deserialize(p.Value.GetRawText(),property.PropertyType));
            }
        }
        var storage=new MsdialLcmsDataStorage {MsdialLcmsParameter=param,IupacDatabase=iupac};
        var files=new List<AnalysisFileBean>();
        var spectra=new List<List<MSDecResult>>();
        var allCollections=new List<List<MSDecResultCollection>>();
        var singleRows=new List<object>();
        for(var i=0;i<2;i++) {
            var file=new AnalysisFileBean {
                AnalysisFileId=i,AnalysisFilePath=Path.GetFullPath(args[2+i]),
                AnalysisFileName=Path.GetFileNameWithoutExtension(args[2+i]),AcquisitionType=acquisition,
                PeakAreaBeanInformationFilePath=output+$".{i}.pai2",
            };
            var provider=new StandardDataProviderFactory().Create(file);
            if(ceSource=="precursor") foreach(var s in provider.LoadMsSpectrums().Where(s=>s.MsLevel>=2))
                s.CollisionEnergy=s.Precursor?.CollisionEnergy ?? 0;
            var peaks=new PeakSpotting(file,0,30).Run(provider,param,null,CancellationToken.None);
            IsotopeEstimator.Process(peaks,param,iupac);
            var summary=new ChromFeatureSummarizer().Summarize(provider,peaks);
            file.ChromPeakFeaturesSummary=summary.ConvertToDto();
            var collections=multiCe?MultiCeAudit.Deconvolute(storage,provider,peaks,file,summary.ConvertToDto()):
                new List<MSDecResultCollection>{new(new Ms2Dec(30,30).GetMS2DecResults(file,provider,peaks,param,summary,iupac,null,CancellationToken.None),-1)};
            if(mspPath is not null) MultiCeAudit.Annotate(mspPath,param,provider,peaks,collections);
            allCollections.Add(collections);
            var primary=collections.OrderBy(c=>c.CollisionEnergy).First();
            spectra.Add(primary.MSDecResults.ToList());
            // Snapshot actual single-file values before the real alignment.
            // This permits one full independent run to verify both boundaries,
            // without recomputing MS2Dec or using Python-produced expectations.
            singleRows.Add(new {
                file_id=i,input_path=file.AnalysisFilePath,
                primary_collision_energy=primary.CollisionEnergy,
                features=peaks.Select((p,k)=>new {
                    peak_id=p.PeakID,precursor_mz=p.PrecursorMz,
                    rt=p.PeakFeature.ChromXsTop.RT.Value,
                    rt_left=p.PeakFeature.ChromXsLeft.RT.Value,rt_right=p.PeakFeature.ChromXsRight.RT.Value,
                    height=p.PeakFeature.PeakHeightTop,area=p.PeakFeature.PeakAreaAboveZero,
                    area_above_baseline=p.PeakFeature.PeakAreaAboveBaseline,
                    signal_to_noise=(double)p.PeakShape.SignalToNoise,
                    estimated_noise=(double)p.PeakShape.EstimatedNoise,
                    ms1_scan=p.MS1RawSpectrumIdTop,ms2_scan=p.MS2RawSpectrumID,
                    isotope_weight_number=p.PeakCharacter.IsotopeWeightNumber,
                    ms2=primary.MSDecResults[k].Spectrum.Select(s=>new {mz=s.Mass,intensity=s.Intensity}).ToArray()
                }).ToArray(),
                collections=collections.Select(c=>new {
                    collision_energy=c.CollisionEnergy,
                    spectra=c.MSDecResults.Select(r=>new {
                        peak_id=r.ScanID,raw_spectrum_id=r.RawSpectrumID,
                        spectrum=r.Spectrum.Select(s=>new {mz=s.Mass,intensity=s.Intensity}).ToArray()
                    }).ToArray()
                }).ToArray()
            });
            await new ChromatogramPeakFeatureCollection(peaks).SerializeAsync(file);
            files.Add(file);
        }
        param.FileID_ClassName=files.ToDictionary(f=>f.AnalysisFileId,f=>sampleClasses?[f.AnalysisFileId] ?? "sample");
        param.FileID_AnalysisFileType=files.ToDictionary(f=>f.AnalysisFileId,f=>sampleTypes is null?AnalysisFileType.Sample:Enum.Parse<AnalysisFileType>(sampleTypes[f.AnalysisFileId]));
        var factory=new LcmsAlignmentProcessFactory(storage,new MsScanMatchResultEvaluator(param.MspSearchParam));
        var aligner=factory.CreatePeakAligner();
        aligner.ProviderFactory=new StandardDataProviderFactory();
        var result=aligner.Alignment(files,new AlignmentFileBean {FilePath=output+".arf2"},null);
        var legacy=new {
            reference_file_id=0,
            samples=files.Select(f=>new {file_id=f.AnalysisFileId,name=f.AnalysisFileName}),
            features=result.AlignmentSpotProperties.Select(s=> {
                var rep=s.AlignedPeakProperties.Single(p=>p.FileID==s.RepresentativeFileID);
                return new {
                    alignment_id=s.AlignmentID,precursor_mz=s.MassCenter,rt=s.TimesCenter.RT.Value,
                    representative_file_id=s.RepresentativeFileID,representative_peak_id=rep.PeakID,
                    detected_count=s.AlignedPeakProperties.Count(p=>p.PeakID>=0),fill_percentage=s.FillParcentage,
                    ms2=spectra[rep.FileID][rep.PeakID].Spectrum.Select(p=>new {mz=p.Mass,intensity=p.Intensity}),
                    values=s.AlignedPeakProperties.Select(p=>new {
                        file_id=p.FileID,peak_id=p.PeakID,master_peak_id=p.MasterPeakID,detected=p.PeakID>=0,gap_filled=p.PeakID<0,
                        precursor_mz=p.Mass,rt=p.ChromXsTop.RT.Value,height=p.PeakHeightTop,area=p.PeakAreaAboveBaseline,sn=p.PeakShape.SignalToNoise,
                    })
                };
            })
        };
        var internalRows=result.AlignmentSpotProperties.Select(s=>new {
            alignment_id=s.AlignmentID,precursor_mz=s.MassCenter,rt=s.TimesCenter.RT.Value,representative_file_id=s.RepresentativeFileID,
            values=s.AlignedPeakProperties.Select(p=>new {
                file_id=p.FileID,peak_id=p.PeakID,precursor_mz=p.Mass,
                rt=p.ChromXsTop.RT.Value,rt_left=p.ChromXsLeft.RT.Value,rt_right=p.ChromXsRight.RT.Value,
                height=p.PeakHeightTop,area=p.PeakAreaAboveBaseline,
                signal_to_noise=(double)p.PeakShape.SignalToNoise,estimated_noise=(double)p.PeakShape.EstimatedNoise,
                ms1_scan=p.MS1RawSpectrumIdTop,ms2_scan=p.PeakID<0?-1:p.MS2RawSpectrumID,
            })
        });
        File.WriteAllText(output,JsonSerializer.Serialize(new {legacy,internal_rows=internalRows,single_rows=singleRows,
            ce_rows=result.AlignmentSpotProperties.Select(s=> {
                var rep=s.AlignedPeakProperties.Single(p=>p.FileID==s.RepresentativeFileID);
                return new {alignment_id=s.AlignmentID,blank_filtered=s.FeatureFilterStatus.IsBlankFiltered,collections=allCollections[rep.FileID].Select(c=>new {
                    collision_energy=c.CollisionEnergy,raw_spectrum_id=c.MSDecResults[rep.PeakID].RawSpectrumID,
                    spectrum=c.MSDecResults[rep.PeakID].Spectrum.Select(p=>new {mz=p.Mass,intensity=p.Intensity})})};
            })}));
    }
}
