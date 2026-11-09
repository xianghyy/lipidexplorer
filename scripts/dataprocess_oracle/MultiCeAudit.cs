using System.Reflection;
using System.Text.Json;
using CompMs.Common.Enum;
using CompMs.Common.Parser;
using CompMs.Common.DataObj.Result;
using CompMs.MsdialCore.Algorithm.Annotation;
using CompMs.MsdialCore.Algorithm;
using CompMs.MsdialCore.DataObj;
using CompMs.MsdialCore.MSDec;
using CompMs.MsdialLcMsApi.Algorithm;
using CompMs.MsdialLcMsApi.Algorithm.Annotation;
using CompMs.MsdialLcMsApi.DataObj;
using CompMs.MsdialLcMsApi.Process;
using CompMs.MsdialLcmsApi.Parameter;

// Invokes the actual archived internal wrapper via reflection. CE adaptation
// is explicit and identical to the Python input adapter, never a library patch.
internal static class MultiCeAudit {
    public static void Run(string[] args) {
        var param=new MsdialLcmsParameter {
            IonMode=IonMode.Positive,MSDataType=MSDataType.Centroid,MS2DataType=MSDataType.Centroid,
            SmoothingLevel=3,MinimumAmplitude=1000,MinimumDatapoints=3,MassSliceWidth=.05f,
            RetentionTimeBegin=0,RetentionTimeEnd=5,MassRangeBegin=490,MassRangeEnd=510,
            Ms2MassRangeBegin=50,Ms2MassRangeEnd=1500,CentroidMs1Tolerance=.01f,CentroidMs2Tolerance=.025f,
            MaxChargeNumber=2,NumThreads=1,RemoveAfterPrecursor=true,KeptIsotopeRange=5f,
        };
        var acquisition=AcquisitionType.AIF;
        var source="provider";
        string? mspPath=null;
        double[]? overrides=null;
        if(args.Length>3) {
            using var document=JsonDocument.Parse(File.ReadAllText(args[3]));
            foreach(var p in document.RootElement.EnumerateObject()) {
                if(p.Name=="CollisionEnergySource") { source=p.Value.GetString()!;continue; }
                if(p.Name=="MspPath") {mspPath=p.Value.GetString();continue;}
                if(p.Name=="SpectrumCEValues") {overrides=p.Value.EnumerateArray().Select(v=>v.GetDouble()).ToArray();continue;}
                if(p.Name=="AcquisitionType") {acquisition=Enum.Parse<AcquisitionType>(p.Value.GetString()!);continue;}
                var property=param.GetType().GetProperty(p.Name) ?? throw new ArgumentException(p.Name);
                var value=property.PropertyType.IsEnum?Enum.Parse(property.PropertyType,p.Value.GetString()!):JsonSerializer.Deserialize(p.Value.GetRawText(),property.PropertyType);
                property.SetValue(param,value);
            }
        }
        var file=new AnalysisFileBean {AnalysisFileId=0,AnalysisFilePath=args[1],AnalysisFileName=Path.GetFileNameWithoutExtension(args[1]),AcquisitionType=acquisition};
        var provider=new StandardDataProviderFactory().Create(file);
        var ms2=provider.LoadMsSpectrums().Where(s=>s.MsLevel>=2).ToArray();
        for(int i=0;i<ms2.Length;i++) {
            if(overrides is {Length:>0}) ms2[i].CollisionEnergy=overrides[i%overrides.Length];
            else if(source=="precursor") ms2[i].CollisionEnergy=ms2[i].Precursor?.CollisionEnergy ?? 0;
        }
        var peaks=new PeakSpotting(file,0,30).Run(provider,param,null,CancellationToken.None);
        var iupac=IupacResourceParser.GetIUPACDatabase();IsotopeEstimator.Process(peaks,param,iupac);
        var summary=new ChromFeatureSummarizer().Summarize(provider,peaks);
        var storage=new MsdialLcmsDataStorage {MsdialLcmsParameter=param,IupacDatabase=iupac};
        var collections=Deconvolute(storage,provider,peaks,file,summary.ConvertToDto(),new ConsoleProgress());
        Console.WriteLine("Complete old MS2Dec collections: "+string.Join(", ",collections.Select(c=>$"CE {c.CollisionEnergy}: {c.MSDecResults.Count} results")));
        if(mspPath is not null) Annotate(mspPath,param,provider,peaks,collections);
        var primary=collections.OrderBy(c=>c.CollisionEnergy).FirstOrDefault();
        var rows=peaks.Select((p,i)=>new {
            peak_id=p.PeakID,precursor_mz=p.PrecursorMz,
            rt=p.PeakFeature.ChromXsTop.RT.Value,rt_left=p.PeakFeature.ChromXsLeft.RT.Value,rt_right=p.PeakFeature.ChromXsRight.RT.Value,
            height=p.PeakFeature.PeakHeightTop,area=p.PeakFeature.PeakAreaAboveZero,area_above_baseline=p.PeakFeature.PeakAreaAboveBaseline,
            signal_to_noise=(double)p.PeakShape.SignalToNoise,estimated_noise=(double)p.PeakShape.EstimatedNoise,
            ms1_scan=p.MS1RawSpectrumIdTop,ms2_scan=p.MS2RawSpectrumID,isotope_weight_number=p.PeakCharacter.IsotopeWeightNumber,
            ms2=(primary?.MSDecResults[i].Spectrum ?? new()).Select(s=>new {mz=s.Mass,intensity=s.Intensity})
        });
        // Serialize directly to a stream. A biological AIF reference can
        // contain millions of ions; constructing one UTF-16 string duplicates
        // the output and can hit the maximum managed-array length. The rows,
        // numeric precision and archived algorithms are unchanged.
        using var output=File.Create(args[2]);
        JsonSerializer.Serialize(output,new {
            targets=provider.LoadCollisionEnergyTargets(),features=rows,
            primary_collision_energy=primary is null?(double?)null:primary.CollisionEnergy,
            annotations=peaks.Select(p=>new {peak_id=p.PeakID,
                candidates=p.MatchResults.MatchResults.Where(h=>!h.Source.HasFlag(SourceType.Unknown)).Select(h=>new {
                    scan_id=h.LibraryID,name=h.Name,total_score=(double)h.TotalScore,
                    reference_matched=h.IsReferenceMatched,annotation_suggested=h.IsAnnotationSuggested,
                    collision_energy=h.CollisionEnergy,spectrum_id=h.SpectrumID})}),
            collections=collections.Select(c=>new {
                collision_energy=c.CollisionEnergy,
                spectra=c.MSDecResults.Select(r=>new {peak_id=r.ScanID,raw_spectrum_id=r.RawSpectrumID,
                    spectrum=r.Spectrum.Select(s=>new {mz=s.Mass,intensity=s.Intensity})})
            })
        });
    }

    internal static List<MSDecResultCollection> Deconvolute(MsdialLcmsDataStorage storage,IDataProvider provider,
        IReadOnlyList<ChromatogramPeakFeature> peaks,AnalysisFileBean file,object summary,IProgress<int>? progress=null) {
        var type=typeof(FileProcess).Assembly.GetType("CompMs.MsdialLcMsApi.Process.SpectrumDeconvolutionProcess",true)!;
        var process=Activator.CreateInstance(type,BindingFlags.Public|BindingFlags.NonPublic|BindingFlags.Instance,null,new object[]{storage},null)!;
        return (List<MSDecResultCollection>)type.GetMethod("Deconvolute")!.Invoke(process,new object?[]{provider,peaks,file,summary,progress,CancellationToken.None})!;
    }

    private sealed class ConsoleProgress : IProgress<int> {
        private int _previous=-1;
        private readonly object _sync=new();
        public void Report(int value) {
            lock(_sync) {
                if(value==_previous)return;
                _previous=value;
                Console.WriteLine($"Old MS2Dec progress: {value}");
            }
        }
    }

    internal static void Annotate(string path,MsdialLcmsParameter param,IDataProvider provider,
        IReadOnlyList<ChromatogramPeakFeature> peaks,List<MSDecResultCollection> collections) {
        var db=new MoleculeDataBase(MspFileParser.MspFileReader(path),"MSP",DataBaseSource.Msp,SourceType.MspDB,path);
        var annotator=new LcmsMspAnnotator(db,param.MspSearchParam,TargetOmics.Metabolomics,"MSP",0);
        var factory=new AnnotationQueryFactory(annotator,param.PeakPickBaseParam,param.MspSearchParam);
        var process=new StandardAnnotationProcess(factory,new MsScanMatchResultEvaluator(param.MspSearchParam),annotator);
        foreach(var collection in collections)
            process.RunAnnotationAsync(peaks,collection,provider,1,null,CancellationToken.None).GetAwaiter().GetResult();
    }
}
