using System.Text.Json;
using System.Diagnostics;
using CompMs.Common.Enum;
using CompMs.Common.Parser;
using CompMs.MsdialCore.Algorithm;
using CompMs.MsdialCore.DataObj;
using CompMs.MsdialLcmsApi.Parameter;
using CompMs.MsdialLcMsApi.Algorithm;
if(args[0]=="read") { RawReaderAudit.Run(args); return; }
if(args[0]=="multi-ce") { MultiCeAudit.Run(args); return; }
if(args[0] is "nominal" or "isotopes") { IsotopeAudit.Run(args); return; }
if(args[0]=="filters") { FiltersAudit.Run(args); return; }
if(args[0]=="align-mode") { await AlignmentModesAudit.Run(args); return; }
if(args[0] is "centroid" or "fit-model" or "deconvolve") { ModesAudit.Run(args); return; }
if(args[0]=="score") { ScoreAudit.Run(args); return; }
if(args[0]=="stored") {
 var stored=await ChromatogramPeakFeatureCollection.LoadAsync(args[1]);
 var savedRows=stored.Items.Select(p=>new { peak_id=p.PeakID, name=p.Name, height=p.PeakFeature.PeakHeightTop, signal_to_noise=(double)p.PeakShape.SignalToNoise, estimated_noise=(double)p.PeakShape.EstimatedNoise, representative=p.MatchResults.Representative, results=p.MatchResults.MatchResults, msp=p.MatchResults.MspBasedMatchResult });
 File.WriteAllText(args[2],JsonSerializer.Serialize(savedRows,new JsonSerializerOptions { NumberHandling=System.Text.Json.Serialization.JsonNumberHandling.AllowNamedFloatingPointLiterals })); return;
}
if(args[0]=="aligned") {
 var alignment=AlignmentResultContainer.Load(new AlignmentFileBean {FilePath=args[1]});
 var savedAlignment=alignment.AlignmentSpotProperties.Select(s=>new {
  alignment_id=s.AlignmentID, precursor_mz=s.MassCenter, rt=s.TimesCenter.RT.Value,
  representative_file_id=s.RepresentativeFileID,
  values=s.AlignedPeakProperties.Select(p=>new {
   file_id=p.FileID, peak_id=p.PeakID, precursor_mz=p.Mass,
   rt=p.ChromXsTop.RT.Value,rt_left=p.ChromXsLeft.RT.Value,rt_right=p.ChromXsRight.RT.Value,
   height=p.PeakHeightTop,area=p.PeakAreaAboveBaseline,
   signal_to_noise=(double)p.PeakShape.SignalToNoise,estimated_noise=(double)p.PeakShape.EstimatedNoise,
   // The native contract uses the real provider scan ID, not the unused
   // legacy MS1RawSpectrumID (zero in this runner). Unfilled MS2RawSpectrumID
   // is also zero for gaps; normalize that unset default to the native -1.
   ms1_scan=p.MS1RawSpectrumIdTop,ms2_scan=p.PeakID<0 ? -1 : p.MS2RawSpectrumID
  }).ToArray()
 }).ToArray();
 File.WriteAllText(args[2],JsonSerializer.Serialize(savedAlignment));return;
}
var clock=Stopwatch.StartNew();
var param=new MsdialLcmsParameter {
 IonMode=args[2]=="Positive"?IonMode.Positive:IonMode.Negative,MSDataType=MSDataType.Centroid,MS2DataType=MSDataType.Centroid,
 SmoothingLevel=3,MinimumAmplitude=1000,MinimumDatapoints=3,MassSliceWidth=.05f,
 RetentionTimeBegin=0,RetentionTimeEnd=20,MassRangeBegin=100,MassRangeEnd=1500,Ms2MassRangeBegin=50,Ms2MassRangeEnd=1500,
 CentroidMs1Tolerance=.01f,CentroidMs2Tolerance=.025f,MaxChargeNumber=2,NumThreads=2,
 RemoveAfterPrecursor=true,KeptIsotopeRange=5f,
};
var acquisition=AcquisitionType.DDA;
double targetCE=-1;
if(args.Length>3) {
 using var method=JsonDocument.Parse(File.ReadAllText(args[3]));
 foreach(var property in method.RootElement.EnumerateObject()) {
  if(property.Name=="AcquisitionType") {acquisition=Enum.Parse<AcquisitionType>(property.Value.GetString()!);continue;}
  if(property.Name=="TargetCE") {targetCE=property.Value.GetDouble();continue;}
  object owner=param;
  var members=property.Name.Split('.');
  foreach(var member in members.SkipLast(1)) owner=owner.GetType().GetProperty(member)?.GetValue(owner) ?? throw new ArgumentException(property.Name);
  var target=owner.GetType().GetProperty(members.Last()) ?? throw new ArgumentException(property.Name);
  object? value=target.PropertyType.IsEnum ? Enum.Parse(target.PropertyType,property.Value.GetString()!) : JsonSerializer.Deserialize(property.Value.GetRawText(),target.PropertyType);
  target.SetValue(owner,value);
 }
}
var file=new AnalysisFileBean {AnalysisFileId=0,AnalysisFilePath=args[0],AnalysisFileName=Path.GetFileNameWithoutExtension(args[0]),AcquisitionType=acquisition};
var provider=new StandardDataProviderFactory().Create(file);
var peaks=new PeakSpotting(file,0,30).Run(provider,param,null,CancellationToken.None);
var iupac=IupacResourceParser.GetIUPACDatabase();
IsotopeEstimator.Process(peaks,param,iupac);
var summary=new ChromFeatureSummarizer().Summarize(provider,peaks);
var dec=new Ms2Dec(30,30).GetMS2DecResults(file,provider,peaks,param,summary,iupac,null,CancellationToken.None,targetCE);
if(args.Length>4 && args[4]=="--debug") {
 File.WriteAllText(args[1]+".debug.json",JsonSerializer.Serialize(new {
  targetCE,summary=summary.ConvertToDto(),
  features=peaks.Select(p=>new {p.PeakID,p.MS2RawSpectrumID,p.MS2RawSpectrumID2CE,target=CompMs.MsdialCore.Utility.DataAccess.GetTargetCEIndexForMS2RawSpectrum(p,targetCE)}),
  spectra=provider.LoadMsNSpectrums(2).Select(p=>new {p.Index,p.CollisionEnergy,precursorCE=p.Precursor?.CollisionEnergy})
 }));
}
var algorithmSeconds=clock.Elapsed.TotalSeconds;
var rows=peaks.Select((p,i)=>new {
 peak_id=p.PeakID,precursor_mz=p.PrecursorMz,rt=p.PeakFeature.ChromXsTop.RT.Value,rt_left=p.PeakFeature.ChromXsLeft.RT.Value,rt_right=p.PeakFeature.ChromXsRight.RT.Value,
 height=p.PeakFeature.PeakHeightTop,area=p.PeakFeature.PeakAreaAboveZero,area_above_baseline=p.PeakFeature.PeakAreaAboveBaseline,
 signal_to_noise=(double)p.PeakShape.SignalToNoise,estimated_noise=(double)p.PeakShape.EstimatedNoise,
 ms1_scan=p.MS1RawSpectrumIdTop,ms2_scan=p.MS2RawSpectrumID,isotope_weight_number=p.PeakCharacter.IsotopeWeightNumber,
 ms2=dec[i].Spectrum.Select(s=>new {mz=s.Mass,intensity=s.Intensity}).ToArray()
}).ToArray();
if(args.Length>4 && args[4].StartsWith("--stages="))
 Ms2StagesAudit.Write(args[1]+".stages.json",args[4].Substring(9),file,provider,peaks,param,summary);
File.WriteAllText(args[1],JsonSerializer.Serialize(rows));
Console.WriteLine($"features={rows.Length} ms2={rows.Count(p=>p.ms2.Length>0)} algorithm_seconds={algorithmSeconds} total_seconds={clock.Elapsed.TotalSeconds}");
