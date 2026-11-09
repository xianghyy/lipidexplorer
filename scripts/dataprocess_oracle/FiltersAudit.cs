using System.Text.Json;
using System.Collections.ObjectModel;
using CompMs.Common.Enum;
using CompMs.Common.DataObj.Result;
using CompMs.MsdialCore.Algorithm.Alignment;
using CompMs.MsdialCore.Algorithm.Annotation;
using CompMs.MsdialCore.DataObj;
using CompMs.MsdialLcmsApi.Parameter;

internal static class FiltersAudit {
    public static void Run(string[] args) {
        using var input=JsonDocument.Parse(File.ReadAllText(args[1]));
        var rows=input.RootElement.EnumerateArray().Select(q=> {
            var types=q.GetProperty("types").EnumerateArray().Select((v,i)=> (i,t:Enum.Parse<AnalysisFileType>(v.GetString()!))).ToDictionary(p=>p.i,p=>p.t);
            var classes=q.GetProperty("classes").EnumerateArray().Select((v,i)=>(i,c:v.GetString()!)).ToDictionary(p=>p.i,p=>p.c);
            var peaks=q.GetProperty("heights").EnumerateArray().Select((h,i)=>new AlignmentChromPeakFeature {
                FileID=i,MasterPeakID=q.GetProperty("detected")[i].GetBoolean()?i:-1,
                PeakHeightTop=h.GetDouble()}).ToList();
            var spot=new AlignmentSpotProperty {AlignedPeakProperties=peaks};
            var param=new MsdialLcmsParameter();
            foreach(var p in q.GetProperty("method").EnumerateObject()) {
                var property=param.GetType().GetProperty(p.Name)!;
                property.SetValue(param,property.PropertyType.IsEnum?Enum.Parse(property.PropertyType,p.Value.GetString()!):JsonSerializer.Deserialize(p.Value.GetRawText(),property.PropertyType));
            }
            var reference=q.GetProperty("reference").GetBoolean();var suggested=q.GetProperty("suggested").GetBoolean();
            if(reference||suggested) spot.MatchResults.AddResult(new MsScanMatchResult {
                Source=SourceType.MspDB,IsReferenceMatched=reference,IsAnnotationSuggested=suggested,TotalScore=.8f});
            var f=new CompositeFilter();
            f.Filters.Add(new PeakCountFilter(param.PeakCountFilter/100*types.Count));
            if(param.QcAtLeastFilter) f.Filters.Add(new QcFilter(types));
            f.Filters.Add(new DetectedNumberFilter(classes,param.NPercentDetectedInOneGroup/100));
            var detected=f.Filter(new[]{spot}).Any();
            var blank=new BlankFilter(types,param.FoldChangeForBlankFiltering,param.BlankFiltering,
                param.IsKeepRefMatchedMetaboliteFeatures,param.IsKeepSuggestedMetaboliteFeatures,
                param.IsKeepRemovableFeaturesAndAssignedTagForChecking,new MsScanMatchResultEvaluator(param.MspSearchParam));
            var keep=blank.Filter(new[]{spot}).Any();
            return new {detected,keep,blank_filtered=spot.FeatureFilterStatus.IsBlankFiltered};
        });
        File.WriteAllText(args[2],JsonSerializer.Serialize(rows));
    }
}
