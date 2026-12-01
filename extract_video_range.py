"""Извлечение телеметрии djmd DJI M300 / Zenmuse H20N.

Лазерный дальномер измеряет наклонное расстояние до центра кадра.
Для сверки с рельефом укажите каталог тайлов и поправку системы высот.
"""
import argparse
import csv
import json
import math
import os
from contextlib import contextmanager
from functools import lru_cache
from pathlib import Path
import statistics
import struct
import subprocess
import tempfile

R = 6371000.0


@lru_cache(maxsize=8)
def load_tile(directory, lat, lon):
    """Тайл ЦМР по целым градусам широты/долготы. None, если файла нет."""
    ns = 'N' if lat >= 0 else 'S'
    ew = 'E' if lon >= 0 else 'W'
    la, lo = f'{ns}{abs(lat):02d}', f'{ew}{abs(lon):03d}'
    for name in (f'Copernicus_DSM_COG_10_{la}_00_{lo}_00_DEM.tif',
                 f'{la}{lo}_FABDEM_V1-2.tif'):
        path = directory / name
        if path.is_file():
            from terrain_raycast import DEM
            return DEM(path)
    return None


def varint(b, i):
    r = s = 0
    while True:
        c = b[i]
        i += 1
        r |= (c & 0x7f) << s
        s += 7
        if c < 0x80:
            return r, i


def zigzag(n):
    """Знаковое целое protobuf (zigzag)."""
    return (n >> 1) ^ -(n & 1)


def decode(b, path, out):
    i = 0
    try:
        while i < len(b):
            k, i = varint(b, i)
            field, wire = k >> 3, k & 7
            p = f'{path}.{field}'
            if wire == 0:
                v, i = varint(b, i)
                out.append((p, v))
            elif wire == 1:
                out.append((p, struct.unpack('<d', b[i:i + 8])[0]))
                i += 8
            elif wire == 5:
                out.append((p, struct.unpack('<f', b[i:i + 4])[0]))
                i += 4
            elif wire == 2:
                length, i = varint(b, i)
                chunk = b[i:i + length]
                i += length
                tmp = []
                if (chunk and not all(32 <= c < 127 for c in chunk)
                        and decode(chunk, p, tmp)):
                    out.extend(tmp)
            else:
                return False
        return True
    except Exception:
        return False


def run(args):
    result = subprocess.run(args, capture_output=True, text=True,
                            encoding='utf-8', errors='replace')
    if result.returncode:
        raise ValueError(result.stderr.strip() or 'ffprobe завершился с ошибкой')
    return result.stdout


def angle(d, key):
    """Угол из protobuf: zigzag / 10."""
    return zigzag(d[key]) / 10 if key in d else None


def fmt(x, pattern='%.1f'):
    """Форматирование значения; пустая строка для None."""
    return '' if x is None else pattern % x


@contextmanager
def atomic_csv(path):
    """Запись во временный файл с атомарной заменой целевого."""
    tmp = tempfile.NamedTemporaryFile(
        mode='w', newline='', encoding='utf-8-sig',
        dir=Path(path).parent, delete=False)
    try:
        with tmp:
            yield tmp
        os.replace(tmp.name, path)
    finally:
        Path(tmp.name).unlink(missing_ok=True)


def process_video(file, frames=False, ffprobe="ffprobe",
                  dem_dir=None, height_offset=0.0):
    """Обработать одно видео: телеметрия djmd -> CSV с координатами цели."""
    streams_json = run([ffprobe, '-v', 'error', '-show_streams',
                        '-of', 'json', file]) or '{}'
    streams = json.loads(streams_json)
    indices = [s['index'] for s in streams.get('streams', [])
               if s.get('codec_tag_string') == 'djmd']
    if not indices:
        print('  нет телеметрии:', file)
        return
    packets = run([ffprobe, '-v', 'error', '-select_streams', str(indices[0]),
                   '-show_packets', '-show_entries', 'packet=pts_time,size,pos',
                   '-of', 'csv=p=0', file]).split()
    out_path = os.path.splitext(file)[0] + '_дальномер.csv'
    last_key = None
    count = 0
    diff_pct_list = []

    with open(file, 'rb') as fh, atomic_csv(out_path) as fo:
        writer = csv.writer(fo, delimiter=';')
        writer.writerow(['время_с', 'широта', 'долгота', 'высота_абс_м',
                         'наклон_подвеса_град', 'курс_подвеса_град', 'курс_БВС_град',
                         'дальномер_м', 'высота_над_целью_м', 'гориз_расстояние_м',
                         'цель_широта', 'цель_долгота', 'фокус_мм', 'ЦМР_м', 'разница_проц'])
        for line in packets:
            parts = line.split(',')
            if len(parts) < 3:
                continue
            time_s, size, pos = float(parts[0]), int(parts[1]), int(parts[2])
            time_key = pos if frames else int(time_s)
            if time_key == last_key:
                continue
            fh.seek(pos)
            pairs = []
            decode(fh.read(size), '', pairs)
            d = dict(pairs)
            if '.6.4' not in d or '.6.5' not in d:
                continue
            last_key = time_key
            count += 1
            lat, lon = math.degrees(d['.6.4']), math.degrees(d['.6.5'])
            altitude = d['.6.6'] / 1000 if '.6.6' in d else None
            pitch = angle(d, '.8.6')
            gimbal_yaw = angle(d, '.8.8')
            drone_yaw = angle(d, '.7.9')
            range_m = d.get('.9.12', 0) / 1000
            height = horizontal = None
            target_lat = target_lon = None
            dem_distance = diff_pct = None
            if pitch is not None and gimbal_yaw is not None:
                if range_m >= 5:
                    height = range_m * math.sin(math.radians(-pitch))
                    horizontal = range_m * math.cos(math.radians(pitch))
                    yaw_rad = math.radians(gimbal_yaw)
                    target_lat = lat + math.degrees(horizontal * math.cos(yaw_rad) / R)
                    target_lon = lon + math.degrees(
                        horizontal * math.sin(yaw_rad)
                        / (R * math.cos(math.radians(lat))))
                tile = (load_tile(dem_dir, math.floor(lat), math.floor(lon))
                        if dem_dir and altitude is not None else None)
                if tile:
                    from terrain_raycast import raycast
                    res = raycast(tile, lat, lon, altitude + height_offset,
                                  pitch, gimbal_yaw)
                    if res:
                        dem_distance = res[1]
                        if range_m >= 5:
                            diff_pct = (dem_distance - range_m) / range_m * 100
                            diff_pct_list.append(diff_pct)
            writer.writerow([
                '%.2f' % time_s if frames else int(time_s),
                '%.6f' % lat, '%.6f' % lon, fmt(altitude), fmt(pitch),
                fmt(gimbal_yaw), fmt(drone_yaw),
                fmt(range_m if range_m else None), fmt(height), fmt(horizontal),
                '' if target_lat is None else '%.6f' % target_lat,
                '' if target_lon is None else '%.6f' % target_lon,
                fmt(d['.5.9']) if '.5.9' in d else '',
                fmt(dem_distance), fmt(diff_pct, '%.0f'),
            ])

    status = '  готово: %s (%d строк)' % (out_path, count)
    if diff_pct_list:
        median = statistics.median(diff_pct_list)
        status += '; ЦМР – дальномер: медиана %+.0f %%' % median
    print(status)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('paths', nargs='*', type=Path, default=[Path('.')],
                        help='Видео или каталог с записями')
    parser.add_argument('--frames', action='store_true',
                        help='Выводить отсчёты по кадрам, а не по секундам')
    parser.add_argument('--ffprobe', default='ffprobe',
                        help='Путь к ffprobe, если его нет в PATH')
    parser.add_argument('--dem-dir', type=Path,
                        help='Каталог тайлов Copernicus DSM или FABDEM')
    parser.add_argument('--height-offset', type=float,
                        help='Поправка к абсолютной высоте БВС, м')
    args = parser.parse_args()

    if args.dem_dir and (not args.dem_dir.is_dir() or args.height_offset is None):
        parser.error('Для сверки с ЦМР укажите существующий каталог и --height-offset.')
    if args.height_offset is not None and (not args.dem_dir
                                           or not math.isfinite(args.height_offset)):
        parser.error('Для поправки высоты требуется конечное число и --dem-dir.')

    for path in args.paths:
        if path.is_dir():
            files = sorted(p for p in path.rglob('*')
                           if p.name.upper().endswith(('_Z.MP4', '_W.MP4', '_T.MP4')))
        elif path.is_file():
            files = [path]
        else:
            parser.error(f'Файл или каталог отсутствует: {path}')
        if not files:
            parser.error(f'В каталоге нет записей _W, _T или _Z: {path}')
        for video in files:
            try:
                process_video(video, args.frames, args.ffprobe,
                              args.dem_dir, args.height_offset)
            except (OSError, ValueError, ImportError) as exc:
                parser.exit(1, f'{video.name}: {exc}\n')


if __name__ == '__main__':
    main()