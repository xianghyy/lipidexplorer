using System.Text.Json;
using CompMs.Common.Components;
using CompMs.Common.DataObj;
using CompMs.Common.Enum;
using CompMs.MsdialCore.MSDec;
using CompMs.MsdialCore.Utility;
using CompMs.MsdialLcmsApi.Parameter;

internal static class ModesAudit {
    public static void Run(string[] args) {
        using var document = JsonDocument.Parse(File.ReadAllText(args[1]));
        var root = document.RootElement;
        var output = new List<object?>();
        foreach (var entry in root.EnumerateArray()) {
            if (args[0] == "centroid") {
                var raw = new RawSpectrum {
                    Spectrum = entry.GetProperty("peaks").EnumerateArray().Select(p => new RawPeakElement { Mz=p[0].GetDouble(), Intensity=p[1].GetDouble() }).ToArray()
                };
                var spectrum = DataAccess.GetCentroidMassSpectra(raw, MSDataType.Profile,
                    (float)entry.GetProperty("threshold").GetDouble(), 0f, 10000f);
                output.Add(spectrum.Select(p => new double[] {p.Mass,p.Intensity}).ToArray());
                continue;
            }
            var times = entry.GetProperty("times").EnumerateArray().Select(x=>x.GetDouble()).ToArray();
            var masses = entry.GetProperty("masses").EnumerateArray().Select(x=>x.GetDouble()).ToArray();
            var traces = entry.GetProperty("traces").EnumerateArray().Select((row,j)=>row.EnumerateArray().Select((v,i)=>new ValuePeak(i,times[i],masses[j],v.GetDouble())).ToArray()).ToList();
            var top = entry.GetProperty("top").GetInt32();
            MSDecResult? result;
            if (args[0] == "fit-model") {
                var vectors = entry.GetProperty("vectors");
                List<float> vector(string key) => vectors.TryGetProperty(key,out var value) ? value.EnumerateArray().Select(x=>(float)x.GetDouble()).ToList() : new List<float>();
                var model = new ModelChromVector {
                    Ms1DecPattern=Enum.Parse<MsDecPattern>(entry.GetProperty("pattern").GetString()!),
                    ChromScanList=Enumerable.Range(0,times.Length).ToList(),RdamScanList=Enumerable.Range(0,times.Length).ToList(),
                    RtArray=times.Select(x=>(float)x).ToList(),TargetIntensityArray=vector("C"),
                    OneLeftIntensityArray=vector("B"),TwoLeftIntensityArray=vector("A"),
                    OneRightIntensityArray=vector("D"),TwoRightInetnsityArray=vector("E"),
                    TargetScanTopInModelChromVector=top,TargetScanLeftInModelChromVector=0,TargetScanRightInModelChromVector=times.Length-1,
                    ModelMzList=new List<double> {masses[0]},EstimatedNoise=1,
                };
                result=MSDecProcess.GetMsDecResult(model,traces);
            } else {
                var param=new MsdialLcmsParameter {MinimumAmplitude=entry.GetProperty("minimum_amplitude").GetSingle(),MinimumDatapoints=3};
                if(entry.TryGetProperty("sigma",out var sigma)) param.SigmaWindowValue=sigma.GetSingle();
                if(entry.TryGetProperty("width",out var width)) param.AveragePeakWidth=width.GetSingle();
                var chroms=traces.Select((p,i)=>new ExtractedIonChromatogram(p,ChromXType.RT,ChromXUnit.Min,masses[i])).ToList();
                result=MSDecHandler.GetMSDecResult(chroms,param,top);
                foreach(var chrom in chroms) chrom.Dispose();
            }
            output.Add(result?.Spectrum.Select(p=>new double[]{p.Mass,p.Intensity}).ToArray());
        }
        File.WriteAllText(args[2],JsonSerializer.Serialize(output,new JsonSerializerOptions {NumberHandling=System.Text.Json.Serialization.JsonNumberHandling.AllowNamedFloatingPointLiterals}));
    }
}
