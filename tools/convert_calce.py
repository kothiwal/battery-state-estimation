"""Convert CALCE INR 18650-20R raw Excel files into small CSV files.

Usage:  python convert_calce.py <folder with the unzipped CALCE files> <output folder>

Output columns: time_s, current_A (+ = discharge), voltage_V, step
The CALCE ".xls" files are really .xlsx, so they are read with openpyxl.
"""
import io, sys, glob, os, re
import numpy as np, openpyxl

def read_sheets(path):
    wb = openpyxl.load_workbook(io.BytesIO(open(path, 'rb').read()), read_only=True)
    head, rows = None, []
    for name in wb.sheetnames:
        ws = wb[name]
        if name == 'Info' or not hasattr(ws, 'iter_rows'):
            continue
        it = ws.iter_rows(values_only=True)
        h = next(it)
        head = head or h
        rows += [r for r in it if r[0] is not None]
    return list(head), rows

def to_arrays(head, rows):
    col = {h: i for i, h in enumerate(head)}
    R = lambda name: np.array([r[col[name]] for r in rows], dtype=float)
    if 'Current(A)' in col:                    # Arbin export
        t, i, v, s = R('Test_Time(s)'), -R('Current(A)'), R('Voltage(V)'), R('Step_Index')
    else:                                      # low-current OCV export (mV / mA)
        t, i, v = R('Duration (sec)'), -R('mA') / 1e3, R('mV') / 1e3
        s = np.zeros_like(t)
    o = np.argsort(t, kind='stable')
    return t[o], i[o], v[o], s[o]

def name_for(path):
    b = os.path.basename(path)
    # the 25/45 C OCV files carry the temperature only in their folder name
    temp = re.search(r'(\d+)C_', b) or re.search(r'_(\d+)C_', path)
    temp = temp.group(1) if temp else '25'
    if 'OCV' in b or 'samallcur' in b or 'lowcurrent' in b.replace(' ', ''):
        return f'OCV_{temp}C'
    if 'Initial capacity' in b:
        return 'capacity_25C'
    prof = re.search(r'(DST|FUDS|US06)', b).group(1)
    soc = re.search(r'(\d+)SOC', b).group(1)
    return f'{prof}_{temp}C_{soc}SOC'

if __name__ == '__main__':
    src, dst = sys.argv[1], sys.argv[2]
    os.makedirs(dst, exist_ok=True)
    for f in sorted(glob.glob(os.path.join(src, '**', '*.xls*'), recursive=True)):
        t, i, v, s = to_arrays(*read_sheets(f))
        out = os.path.join(dst, name_for(f) + '.csv')
        np.savetxt(out, np.c_[t, i, v, s], delimiter=',', fmt=['%.3f', '%.5f', '%.5f', '%d'],
                   header='time_s,current_A,voltage_V,step', comments='')
        print(f'{os.path.basename(f):55s} -> {os.path.basename(out):22s} {len(t):7d} rows')
