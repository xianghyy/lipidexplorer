using System.Text.Json;
using CompMs.Common.Algorithm.IsotopeCalc;
using CompMs.Common.Components;
using CompMs.Common.Enum;
using CompMs.Common.Parser;
using CompMs.MsdialCore.Algorithm;
using CompMs.MsdialCore.DataObj;
using CompMs.MsdialLcmsApi.Parameter;

internal static class IsotopeAudit {
    public static void Run(string[] args) {
        using var input=JsonDocument.Parse(File.ReadAllText(args[1]));
        var iupac=IupacResourceParser.GetIUPACDatabase();
        if(args[0]=="nominal") {
            var output=input.RootElement.EnumerateArray().Select(q=> {
                var mass=q.GetProperty("mass").GetDouble();
                var n=Math.Max(1,(int)(mass/14));
                var formula=$"C{n}H{n*2}";
                var peaks=IsotopeCalculator.GetNominalIsotopeProperty(formula,q.GetProperty("filter_mass").GetInt32(),iupac);
                return new {mass,formula,profile=peaks.IsotopeProfile.Select(p=>p.RelativeAbundance)};
            });
            File.WriteAllText(args[2],JsonSerializer.Serialize(new {profiles=output,
                elements=new[]{"C","H"}.ToDictionary(e=>e,e=>iupac.ElementName2AtomElementProperties[e].Select(a=>new {a.ExactMass,a.NaturalRelativeAbundance}))}));
            return;
        }
        var cases=input.RootElement.EnumerateArray().Select(q=> {
            var param=new MsdialLcmsParameter {MaxChargeNumber=q.GetProperty("max_charge").GetInt32(),
                CentroidMs1Tolerance=.01f,IsBrClConsideredForIsotopes=q.GetProperty("brcl").GetBoolean()};
            var peaks=q.GetProperty("peaks").EnumerateArray().Select((p,i)=> {
                var feature=new ChromatogramPeakFeature {PeakID=i,MasterPeakID=i};
                feature.PeakFeature.Mass=p[0].GetDouble();feature.PeakFeature.PeakHeightTop=p[1].GetDouble();
                feature.PeakFeature.ChromXsTop=new ChromXs(p[2].GetDouble(),ChromXType.RT,ChromXUnit.Min);
                return feature;
            }).ToList();
            IsotopeEstimator.Process(peaks,param,iupac);
            return peaks.Select(p=>new {weight=p.PeakCharacter.IsotopeWeightNumber,charge=p.PeakCharacter.Charge,parent=p.PeakCharacter.IsotopeParentPeakID});
        });
        File.WriteAllText(args[2],JsonSerializer.Serialize(cases));
    }
}
