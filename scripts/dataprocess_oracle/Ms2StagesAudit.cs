using System.Text.Json;
using CompMs.Common.Components;
using CompMs.Common.DataObj;
using CompMs.Common.Enum;
using CompMs.MsdialCore.Algorithm;
using CompMs.MsdialCore.DataObj;
using CompMs.MsdialCore.Utility;
using CompMs.MsdialLcmsApi.Parameter;

// Trace extraction from the exact archived classes, before model fitting.
internal static class Ms2StagesAudit {
    public static void Write(string output, string selection, AnalysisFileBean file,
        IDataProvider provider, IReadOnlyList<ChromatogramPeakFeature> peaks,
        MsdialLcmsParameter param, ChromatogramPeaksDataSummary summary) {
        var ids = selection.Split(',').Select(int.Parse).ToHashSet();
        var rows = new List<object>();
        foreach (var peak in peaks.Where(p => ids.Contains(p.PeakID))) {
            var spec = provider.LoadMsSpectrumFromIndex(peak.MS2RawSpectrumID);
            var topIntensity = spec.Spectrum.DefaultIfEmpty().Max(p => p.Intensity);
            var raw = DataAccess.GetCentroidMassSpectra(spec, param.MS2DataType,
                param.AmplitudeCutoff, param.Ms2MassRangeBegin, param.Ms2MassRangeEnd);
            var masses = raw.Where(p => p.Intensity >= param.AmplitudeCutoff
                && p.Intensity >= topIntensity * param.ChromDecBaseParam.RelativeAmplitudeCutoff
                && (!param.RemoveAfterPrecursor || p.Mass <= peak.PrecursorMz + param.KeptIsotopeRange))
                .Select(p => (double)p.Mass).ToList();
            var (start, end) = summary.GetPeakRange(peak);
            var spectra = new RawSpectra(provider, param.IonMode, file.AcquisitionType);
            var ms1 = ((Chromatogram)spectra.GetMS1ExtractedChromatogram(
                new MzRange(peak.PrecursorMz, param.CentroidMs1Tolerance),
                new ChromatogramRange(start, end, ChromXType.RT, ChromXUnit.Min))).AsPeakArray();
            var top = Enumerable.Range(0, ms1.Count).MinBy(i => Math.Abs(ms1[i].ChromXs.Value - peak.ChromXs.Value));
            var products = DataAccess.GetMs2ValuePeaks(provider, peak.PrecursorMz,
                ms1[0].ID, ms1[ms1.Count - 1].ID, masses, param, file.AcquisitionType, -1);
            if(products[0].Length > 1 && products[0].Length < ms1.Count - 1)
                top = Enumerable.Range(0, products[0].Length).MinBy(i => Math.Abs(products[0][i].Time - peak.ChromXs.Value));
            var traces = new List<double[]>();
            foreach(var (values, mass) in products.Zip(masses)) {
                using var chrom = new ExtractedIonChromatogram(values, ChromXType.RT, ChromXUnit.Min, mass)
                    .ChromatogramSmoothing(param.SmoothingMethod, param.SmoothingLevel);
                // Actual smoothed ValuePeak buffer, respecting its active size.
                var fields = typeof(Chromatogram).GetFields(System.Reflection.BindingFlags.NonPublic|System.Reflection.BindingFlags.Instance);
                var valuesField = fields.Single(f => f.FieldType == typeof(ValuePeak[]));
                var data = (ValuePeak[])valuesField.GetValue(chrom)!;
                traces.Add(data.Take(products[0].Length).Select(p => p.Intensity).ToArray());
            }
            rows.Add(new {peak_id=peak.PeakID, start, end,
                ms1_times=ms1.Select(p=>p.ChromXs.Value), ms1_ids=ms1.Select(p=>p.ID),
                summary=summary.ConvertToDto(), times=products[0].Select(p => p.Time),
                scans=products[0].Select(p=>p.Id), masses, traces, top,
                minimum_amplitude=(double)param.MinimumAmplitude});
        }
        File.WriteAllText(output, JsonSerializer.Serialize(rows));
    }
}
