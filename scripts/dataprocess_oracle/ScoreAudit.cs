using System.Text.Json;
using CompMs.Common.Components;
using CompMs.Common.DataObj.Property;
using CompMs.Common.DataObj.Result;
using CompMs.Common.Enum;
using CompMs.Common.Parameter;
using CompMs.Common.Parser;
using CompMs.MsdialCore.Algorithm.Annotation;
using CompMs.MsdialCore.DataObj;
using CompMs.MsdialLcMsApi.Algorithm.Annotation;
static class ScoreAudit {
 public static void Run(string[] args) {
  var refs=MspFileParser.MspFileReader(args[3]);
  var db=new MoleculeDataBase(refs,"MSP",DataBaseSource.Msp,SourceType.MspDB,args[3]);
  var param=new MsRefSearchParameterBase();
  var annotator=new LcmsMspAnnotator(db,param,TargetOmics.Metabolomics,"MSP",0);
  var queries=JsonDocument.Parse(File.ReadAllText(args[1])).RootElement;var output=new List<object>();var used=new HashSet<int>();
  foreach(var q in queries.EnumerateArray()) {
   if(q.GetProperty("isotope_weight_number").GetInt32()!=0) continue;
   var mz=q.GetProperty("precursor_mz").GetDouble();
   var spectrum=q.GetProperty("ms2").EnumerateArray().Select(p=>new SpectrumPeak(p.GetProperty("mz").GetDouble(),p.GetProperty("intensity").GetDouble())).ToList();
   var property=new MSIonProperty(mz,new ChromXs(),IonMode.Negative,AdductIon.Default,-1);
   var scan=new MSScanProperty{PrecursorMz=mz,Spectrum=spectrum};
   var query=new AnnotationQuery(property,scan,new List<IsotopicPeak>(),new IonFeatureCharacter(),param,null);
   var hits=annotator.FindCandidates(query);foreach(var hit in hits)used.Add(hit.LibraryID);
   output.Add(new {peak_id=q.GetProperty("peak_id").GetInt32(),candidates=hits.Select(h=>new {scan_id=h.LibraryID,name=h.Name,total_score=(double)h.TotalScore,weighted=(double)h.WeightedDotProduct,simple=(double)h.SimpleDotProduct,reverse=(double)h.ReverseDotProduct,matched=(double)h.MatchedPeaksPercentage,count=(double)h.MatchedPeaksCount,reference_matched=h.IsReferenceMatched,suggested=h.IsAnnotationSuggested}).ToArray()});
  }
  File.WriteAllText(args[2],JsonSerializer.Serialize(output));
  File.WriteAllText(args[2]+".refs.json",JsonSerializer.Serialize(refs.Where(r=>used.Contains(r.ScanID)).Select(r=>new {scan_id=r.ScanID,name=r.Name,precursor_mz=r.PrecursorMz,inchikey=r.InChIKey,spectrum=r.Spectrum.Select(p=>new[]{p.Mass,p.Intensity}).ToArray()})));
 }
}
