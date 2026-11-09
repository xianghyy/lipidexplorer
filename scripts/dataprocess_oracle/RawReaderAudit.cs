using System.Text.Json;
using CompMs.RawDataHandler.Core;

// Development-only oracle: read through the archived, unmodified provider.
internal static class RawReaderAudit {
    public static void Run(string[] args) {
        try {
            using var access = new RawDataAccess(args[1], 0, false, false, false);
            var measurement = access.GetMeasurement();
            var rows = measurement.SpectrumList.Select(s => new {
                index = s.Index, rt = s.ScanStartTime, level = s.MsLevel,
                polarity = s.ScanPolarity.ToString(), collision_energy = s.CollisionEnergy,
                precursor_collision_energy = s.Precursor?.CollisionEnergy,
                mz = s.Spectrum.Select(p => p.Mz).ToArray(),
                intensity = s.Spectrum.Select(p => p.Intensity).ToArray(),
            }).ToArray();
            File.WriteAllText(args[2], JsonSerializer.Serialize(new { ok = true, spectra = rows }));
        } catch (Exception ex) {
            File.WriteAllText(args[2], JsonSerializer.Serialize(new {
                ok = false, error = ex.GetType().FullName, message = ex.Message,
            }));
        }
    }
}
