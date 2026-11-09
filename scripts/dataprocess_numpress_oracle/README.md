# Independent MS-Numpress reference (development only)

`MSNumpress.cpp` and `MSNumpress.hpp` are unmodified official files from
[ms-numpress/ms-numpress](https://github.com/ms-numpress/ms-numpress/tree/61acddbce26db586d1cf4e873f2acf225c9d8526/src/main/cpp),
commit `61acddbce26db586d1cf4e873f2acf225c9d8526`. SHA-256 and Apache-2.0
provenance are recorded in `provenance.json`. License and translation notice
are retained in `LipidExplorer/dataprocess/licenses/`.

`wrapper.cpp` exposes encode/decode through a small C interface. Its singleton
zero encoder case chooses a valid finite fixed point; decoding is still the
unmodified official routine. `verify_dataprocess_inputs.py` compiles this oracle
into its temporary output directory with `g++`, then obtains encoded bytes and
expected decoded values independently of the Python decoder.

```bash
python scripts/verify_dataprocess_inputs.py --output /tmp/numpress_check
```

The verifier checks 44 decoder cases and eight full processing/alignment cases:
signed int32, signed int64, linear/PIC and linear/SLOF, each with and without
zlib. Because the deployed old reader lacks these encodings, algorithm
comparisons use lossless float64 representations of the official decoded
values. This does not remove the quantization inherent in Numpress encoding;
it checks exact decoding and migration results on the decoded input.

Production uses `LipidExplorer/dataprocess/prossmzml/numpress.py` only. It does
not compile, import or call this C++ reference, or require a .NET runtime.
