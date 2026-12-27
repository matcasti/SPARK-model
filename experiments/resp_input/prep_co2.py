# ==============================================================================
# experiments/resp_input/prep_co2.py -- EXPERIMENTAL. Expired CO2 of the Lancaster data (500 Hz), read straight from the zip (nothing extracted)
# and reduced to 10 Hz means, on the same clock as the R peaks.   .venv/bin/python3 -I experiments/resp_input/prep_co2.py <BlockerData.zip> <output folder>
# ==============================================================================
import sys, io, os, zipfile
import numpy as np, pandas as pd
zpath, out = sys.argv[1], sys.argv[2]; os.makedirs(out, exist_ok=True); z = zipfile.ZipFile(zpath)
for info in sorted(z.infolist(), key=lambda i: i.filename):
    if not info.filename.endswith('/CO2 Concentration.dat'): continue
    name = info.filename.split('/')[0]; dest = os.path.join(out, f'co2_{name}.csv')
    if os.path.exists(dest): continue
    with z.open(info) as f: raw = f.read()
    raw = raw.replace(b'\x00', b'')
    df = pd.read_csv(io.BytesIO(raw), sep='\t', header=None, names=['t', 'v']).apply(pd.to_numeric, errors='coerce').dropna(); del raw
    b = np.floor(df.t.values * 10).astype(np.int64); g = df.groupby(b).v.mean().reset_index(); g.columns = ['t', 'co2']; g['t'] = (g['t'] + 0.5) / 10
    g.to_csv(dest, index=False, float_format='%.5g'); print(name, len(g), 'samples at 10 Hz', flush=True)
