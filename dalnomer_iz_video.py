"""Извлечение телеметрии djmd DJI M300 / Zenmuse H20N.
Лазерный дальномер измеряет наклонное расстояние до центра кадра.
Для сверки с рельефом укажите каталог тайлов и поправку системы высот.
"""
from contextlib import contextmanager
import tempfile
import argparse
import csv
from functools import lru_cache
import json
import math
import os
from pathlib import Path
import struct
import subprocess

R = 6371000.0


@lru_cache(maxsize=4)
def load_tile(directory, lat, lon):
    ns = 'N' if lat >= 0 else 'S'
    ew = 'E' if lon >= 0 else 'W'
    la, lo = f'{ns}{abs(lat):02d}', f'{ew}{abs(lon):03d}'
    for name in (f'Copernicus_DSM_COG_10_{la}_00_{lo}_00_DEM.tif', f'{la}{lo}_FABDEM_V1-2.tif'):
        path = directory / name
        if path.is_file():
            from dem_luch import DEM
            return DEM(path)
    return None


# ---------- разбор телеметрии ----------
def varint(b, i):
    r = s = 0
    while True:
        c = b[i]; i += 1; r |= (c & 0x7f) << s; s += 7
        if c < 0x80:
            return r, i


def zz(n):
    """Знаковое целое protobuf (zigzag)."""
    return (n >> 1) ^ -(n & 1)


def dec(b, path, out):
    i = 0
    try:
        while i < len(b):
            k, i = varint(b, i); f, w = k >> 3, k & 7; p = '%s.%d' % (path, f)
            if w == 0:
                v, i = varint(b, i); out.append((p, v))
            elif w == 1:
                out.append((p, struct.unpack('<d', b[i:i+8])[0])); i += 8
            elif w == 5:
                out.append((p, struct.unpack('<f', b[i:i+4])[0])); i += 4
            elif w == 2:
                l, i = varint(b, i); s = b[i:i+l]; i += l
                tmp = []
                if s and not all(32 <= c < 127 for c in s) and dec(s, p, tmp):
                    out.extend(tmp)
            else:
                return False
        return True
    except Exception:
        return False


def run(args):
    result = subprocess.run(args, capture_output=True, text=True, encoding='utf-8', errors='replace')
    if result.returncode:
        raise ValueError(result.stderr.strip() or 'ffprobe завершился с ошибкой')
    return result.stdout


def ugol(d, key):
    return zz(d[key]) / 10 if key in d else None


def f1(x, fmt='%.1f'):
    return '' if x is None else fmt % x


@contextmanager
def atomic_csv(path):
    tmp = tempfile.NamedTemporaryFile(mode='w', newline='', encoding='utf-8-sig',
                                      dir=Path(path).parent, delete=False)
    try:
        with tmp:
            yield tmp
        os.replace(tmp.name, path)
    finally:
        Path(tmp.name).unlink(missing_ok=True)


def one(f, kadry=False, ffprobe="ffprobe", dem_dir=None, height_offset=0.0):
    j = json.loads(run([ffprobe, '-v', 'error', '-show_streams', '-of', 'json', f]) or '{}')
    idx = [s['index'] for s in j.get('streams', []) if s.get('codec_tag_string') == 'djmd']
    if not idx:
        print('  нет телеметрии:', f); return
    lines = run([ffprobe, '-v', 'error', '-select_streams', str(idx[0]), '-show_packets',
                 '-show_entries', 'packet=pts_time,size,pos', '-of', 'csv=p=0', f]).split()
    out_path = os.path.splitext(f)[0] + '_дальномер.csv'
    last = None; n = 0; razn = []
    with open(f, 'rb') as fh, atomic_csv(out_path) as fo:
        w = csv.writer(fo, delimiter=';')
        w.writerow(['время_с', 'широта', 'долгота', 'высота_абс_м',
                    'наклон_подвеса_град', 'курс_подвеса_град', 'курс_БВС_град',
                    'дальномер_м', 'высота_над_целью_м', 'гориз_расстояние_м',
                    'цель_широта', 'цель_долгота', 'фокус_мм', 'ЦМР_м', 'разница_проц'])
        for line in lines:
            parts = line.split(',')
            if len(parts) < 3:
                continue
            t, sz, pos = float(parts[0]), int(parts[1]), int(parts[2])
            tk = pos if kadry else int(t)
            if tk == last:
                continue
            fh.seek(pos); o = []; dec(fh.read(sz), '', o); d = dict(o)
            if '.6.4' not in d or '.6.5' not in d:
                continue
            last = tk; n += 1
            lat, lon = math.degrees(d['.6.4']), math.degrees(d['.6.5'])
            z = d['.6.6'] / 1000 if '.6.6' in d else None
            pitch, gyaw, dyaw = ugol(d, '.8.6'), ugol(d, '.8.8'), ugol(d, '.7.9')
            r = d.get('.9.12', 0) / 1000
            h = gor = tlat = tlon = dm = dp = None
            if pitch is not None and gyaw is not None:
                if r >= 5:
                    h = r * math.sin(math.radians(-pitch)); gor = r * math.cos(math.radians(pitch))
                    y = math.radians(gyaw)
                    tlat = lat + math.degrees(gor * math.cos(y) / R)
                    tlon = lon + math.degrees(gor * math.sin(y) / (R * math.cos(math.radians(lat))))
                dd = load_tile(dem_dir, math.floor(lat), math.floor(lon)) if dem_dir and z is not None else None
                if dd:
                    from dem_luch import luch
                    res = luch(dd, lat, lon, z + height_offset, pitch, gyaw)
                    if res:
                        dm = res[1]
                        if r >= 5:
                            dp = (dm - r) / r * 100; razn.append(dp)
            w.writerow(['%.2f' % t if kadry else int(t),
                        '%.6f' % lat, '%.6f' % lon, f1(z), f1(pitch), f1(gyaw), f1(dyaw),
                        f1(r if r else None), f1(h), f1(gor),
                        '' if tlat is None else '%.6f' % tlat, '' if tlon is None else '%.6f' % tlon,
                        f1(d['.5.9']) if '.5.9' in d else '', f1(dm), f1(dp, '%.0f')])
    s = '  готово: %s (%d строк)' % (out_path, n)
    if razn:
        razn.sort(); s += '; ЦМР – дальномер: медиана %+.0f %%' % razn[len(razn)//2]
    print(s)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('paths', nargs='*', type=Path, default=[Path('.')], help='Видео или каталог с записями')
    parser.add_argument('--kadry', action='store_true', help='Выводить отсчёты по кадрам')
    parser.add_argument('--ffprobe', default='ffprobe', help='Путь к ffprobe, если его нет в PATH')
    parser.add_argument('--dem-dir', type=Path, help='Каталог тайлов Copernicus DSM или FABDEM')
    parser.add_argument('--height-offset', type=float, help='Поправка к абсолютной высоте БВС, м')
    args = parser.parse_args()
    if args.dem_dir and (not args.dem_dir.is_dir() or args.height_offset is None):
        parser.error('Для сверки с ЦМР укажите существующий каталог и --height-offset.')
    if args.height_offset is not None and (not args.dem_dir or not math.isfinite(args.height_offset)):
        parser.error('Для поправки высоты требуется конечное число и --dem-dir.')
    for path in args.paths:
        if path.is_dir():
            files = sorted(p for p in path.rglob('*') if p.name.upper().endswith(('_Z.MP4', '_W.MP4', '_T.MP4')))
        elif path.is_file():
            files = [path]
        else:
            parser.error(f'Файл или каталог отсутствует: {path}')
        if not files:
            parser.error(f'В каталоге нет записей _W, _T или _Z: {path}')
        for video in files:
            try:
                one(video, args.kadry, args.ffprobe, args.dem_dir, args.height_offset)
            except (OSError, ValueError, ImportError) as exc:
                parser.exit(1, f'{video.name}: {exc}\\n')


if __name__ == '__main__':
    main()
