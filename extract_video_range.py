"""Извлечение телеметрии djmd DJI M300 / Zenmuse H20N.

Дальность относится к отражателю. Принадлежность отражения животному требует проверки.
Для сверки с рельефом укажите каталог тайлов и поправки высоты для каждой модели.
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
def load_tile(directory, lat, lon, model=None):
    """Тайл ЦМР по целым градусам широты/долготы. None, если файла нет."""
    ns = 'N' if lat >= 0 else 'S'
    ew = 'E' if lon >= 0 else 'W'
    la, lo = f'{ns}{abs(lat):02d}', f'{ew}{abs(lon):03d}'
    names = {"GLO30": f'Copernicus_DSM_COG_10_{la}_00_{lo}_00_DEM.tif',
             "FABDEM": f'{la}{lo}_FABDEM_V1-2.tif'}
    if model is None:
        for name in names:
            tile = load_tile(directory, lat, lon, name)
            if tile is not None:
                return tile
        return None
    path = directory / names[model]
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
                if length > len(b) - i:
                    return False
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
                  dem_dir=None, height_offset=None, fabdem_offset=None,
                  output_dir=None, packet_index=None, *, extended=False):
    """Обработать одно видео: телеметрия djmd -> CSV с координатами цели."""
    if packet_index is not None:
        packets = (f'{t},{size},{pos}' for t,size,pos in packet_index)
    else:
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
    if output_dir:
        out_path = Path(output_dir) / Path(out_path).name
    extended = extended or fabdem_offset is not None or output_dir is not None or packet_index is not None
    if extended and Path(out_path).exists():
        raise FileExistsError(f'Таблица уже существует: {out_path}')
    if extended:
        offsets = {'GLO30': height_offset, 'FABDEM': fabdem_offset}
    else:
        offsets = {None: 0.0 if height_offset is None else height_offset}
    last_key = None
    count = 0
    diff_pct_list = {key: [] for key in offsets}

    with open(file, 'rb') as fh, atomic_csv(out_path) as fo:
        writer = csv.writer(fo, delimiter=';')
        columns = ['время_с', 'широта', 'долгота', 'высота_абс_м',
                         'наклон_подвеса_град', 'курс_подвеса_град', 'курс_БВС_град',
                         'дальномер_м', 'высота_над_целью_м', 'гориз_расстояние_м',
                         'цель_широта', 'цель_долгота', 'фокус_мм']
        if extended:
            columns.extend(['GLO30_м', 'GLO30_проц',
                         'FABDEM_м', 'FABDEM_проц', 'статус_дальномера',
                         'поправка_GLO30_м', 'поправка_FABDEM_м'])
        else:
            columns.extend(['ЦМР_м', 'разница_проц'])
        writer.writerow(columns)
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
            if not decode(fh.read(size), '', pairs):
                continue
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
            range_m = d['.9.12'] / 1000 if '.9.12' in d else None
            valid = range_m is not None and 5 <= range_m <= 1200
            status = ('нет поля' if range_m is None else 'ноль' if range_m == 0
                      else 'в диапазоне' if valid else 'вне диапазона')
            height = horizontal = None
            target_lat = target_lon = None
            values = [None] * 4
            if pitch is not None and gimbal_yaw is not None:
                if valid:
                    height = range_m * math.sin(math.radians(-pitch))
                    horizontal = 0.0 if pitch == -90 else range_m * abs(math.cos(math.radians(pitch)))
                    yaw_rad = math.radians(gimbal_yaw + (180 if pitch < -90 else 0))
                    target_lat = lat + math.degrees(horizontal * math.cos(yaw_rad) / R)
                    target_lon = lon + math.degrees(
                        horizontal * math.sin(yaw_rad)
                        / (R * math.cos(math.radians(lat))))
                for k, (model, correction) in enumerate(offsets.items()):
                    if dem_dir is None or altitude is None or correction is None:
                        continue
                    tile = load_tile(Path(dem_dir), math.floor(lat), math.floor(lon), model)
                    if tile is None:
                        continue
                    from terrain_raycast import raycast
                    res = raycast(tile, lat, lon, altitude + correction, pitch, gimbal_yaw)
                    if res:
                        values[2*k] = res[1]
                        if valid:
                            pct = (res[1] - range_m) / range_m * 100
                            values[2*k+1] = pct
                            diff_pct_list[model].append(pct)
            if extended:
                extra = [*values, status, height_offset, fabdem_offset]
            else:
                extra = [fmt(values[0]), fmt(values[1], '%.0f')]
                altitude = fmt(altitude)
                range_m = fmt(range_m or None)
                height, horizontal = fmt(height), fmt(horizontal)
            writer.writerow([
                '%.2f' % time_s if frames else int(time_s),
                '%.6f' % lat, '%.6f' % lon, altitude, fmt(pitch),
                fmt(gimbal_yaw), fmt(drone_yaw),
                range_m, height, horizontal,
                '' if target_lat is None else '%.6f' % target_lat,
                '' if target_lon is None else '%.6f' % target_lon,
                fmt(d['.5.9']) if '.5.9' in d else '',
                *extra,
            ])

    status = '  готово: %s (%d строк)' % (out_path, count)
    for name, diffs in diff_pct_list.items():
        if diffs and not extended:
            status += '; ЦМР – дальномер: медиана %+.0f %%' % statistics.median(diffs)
        elif diffs:
            status += f'; {name}: медиана {statistics.median(diffs):+.3f}%'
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
                        help='Поправка для первой доступной модели, м (сначала Copernicus)')
    parser.add_argument('--extended', action='store_true',
                        help='Расширенный CSV с полной точностью и статусом показания')
    parser.add_argument('--glo-offset', type=float,
                        help='Поправка только для GLO-30, м')
    parser.add_argument('--fabdem-offset', type=float, help='Поправка только для FABDEM, м')
    parser.add_argument('--output-dir', type=Path, help='Отдельная папка вывода')
    args = parser.parse_args()
    if args.glo_offset is not None and args.height_offset is not None:
        parser.error('Укажите только один из параметров --height-offset или --glo-offset.')
    extended = args.extended or args.glo_offset is not None
    height_offset = args.glo_offset if args.glo_offset is not None else args.height_offset
    offsets = [v for v in (height_offset, args.fabdem_offset) if v is not None]
    if bool(offsets) != bool(args.dem_dir) or any(not math.isfinite(v) for v in offsets):
        parser.error('Для расчёта задайте --dem-dir и конечную поправку каждой нужной модели.')
    if args.dem_dir and not args.dem_dir.is_dir():
        parser.error('Нет каталога моделей.')
    if args.output_dir:
        args.output_dir.mkdir(parents=True, exist_ok=True)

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
                              args.dem_dir, height_offset, args.fabdem_offset,
                              args.output_dir, extended=extended)
            except (OSError, ValueError, ImportError) as exc:
                parser.exit(1, f'{video.name}: {exc}\n')


if __name__ == '__main__':
    main()