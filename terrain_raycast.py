"""Расстояние от БВС до точки на земле по ЦМР: луч из камеры (курс, наклон)
пересекается с рельефом.

Высота БВС над уровнем моря = высота точки взлёта (по ЦМР или из метаданных)
+ относительная высота.

Поддерживаются тайлы PixelIsPoint и PixelIsArea по метаданным растра.
"""
import math

from PIL import Image

R = 6371000.0


class DEM:
    """ЦМР на сетке PixelIsPoint или PixelIsArea в EPSG:4326."""

    def __init__(self, path):
        with Image.open(path) as image:
            keys = image.tag_v2[34735]
            geo = {
                keys[i]: keys[i + 3]
                for i in range(4, len(keys), 4)
                if keys[i + 1] == 0 and keys[i + 2] == 1
            }
            if geo.get(2048) != 4326:
                raise ValueError("Ожидается GeoTIFF в EPSG:4326.")
            raster_type = geo.get(1025)
            if raster_type not in (1, 2):
                raise ValueError("Ожидается PixelIsArea (1) или PixelIsPoint (2).")
            self.pixel_is_point = raster_type == 2
            self.dx, self.dy = image.tag_v2[33550][:2]
            self.lon0, self.lat0 = image.tag_v2[33922][3:5]
            self.image = image.copy()

    def height(self, lat, lon):
        """Высота в точке или nan, если точка вне DEM или данных нет."""
        x = (lon - self.lon0) / self.dx
        y = (self.lat0 - lat) / self.dy
        if not self.pixel_is_point:
            x -= 0.5
            y -= 0.5
        c, r = math.floor(x), math.floor(y)
        if not (0 <= c < self.image.width - 1 and 0 <= r < self.image.height - 1):
            return math.nan
        values = [self.image.getpixel((c + dc, r + dr)) for dr in (0, 1) for dc in (0, 1)]
        if any(not math.isfinite(h) or h < -1000 for h in values):
            return math.nan
        a, b, c_val, d = values
        fx, fy = x - c, y - r
        return (a * (1 - fx) + b * fx) * (1 - fy) + (c_val * (1 - fx) + d * fx) * fy


def offset(lat, lon, east_m, north_m):
    """Сместить точку на east_m к востоку и north_m к северу (м)."""
    return (
        lat + math.degrees(north_m / R),
        lon + math.degrees(east_m / (R * math.cos(math.radians(lat)))),
    )


def raycast(dem, lat, lon, z_abs, pitch, yaw, step=0.5, maxd=3000):
    """Луч из точки (lat, lon, z_abs) по курсу yaw и наклону pitch (вниз < 0).

    Возвращает (горизонтальное расстояние, наклонное расстояние,
    высота земли, lat, lon) или None, если луч вышел за DEM
    или не нашёл пересечения за maxd метров.
    """
    if not all(map(math.isfinite, (pitch, yaw, step, maxd, z_abs))) or step <= 0 or maxd <= 0:
        raise ValueError("Неверные параметры луча")
    if pitch >= -0.5 or pitch <= -180:
        return None
    if pitch == -90:
        surface = dem.height(lat, lon)
        if not math.isfinite(surface) or z_abs <= surface:
            return None
        return 0.0, z_abs - surface, surface, lat, lon
    if pitch < -90:
        # После прохода через надир горизонтальная проекция направлена обратно.
        pitch = -180 - pitch
        yaw = (yaw + 180) % 360
    if pitch >= -0.5:
        return None
    tg = math.tan(math.radians(-pitch))
    s, c = math.sin(math.radians(yaw)), math.cos(math.radians(yaw))
    d = step
    while d < maxd:
        la, lo = offset(lat, lon, d * s, d * c)
        zr = z_abs - d * tg
        zg = dem.height(la, lo)
        if not math.isfinite(zg):
            return None
        if zr <= zg:
            return d, math.hypot(d, z_abs - zg), zg, la, lo
        d += step
    return None


def raycast_pixel(dem, lat, lon, z_abs, pitch, yaw, u, v, W, H, f_px,
                  step=0.25, maxd=3000):
    """Луч через пиксель (u, v) кадра W×H (пинхол, f_px), камера с наклоном
    pitch и курсом yaw (крен 0)."""
    x, y, zc = (u - W / 2) / f_px, (v - H / 2) / f_px, 1.0
    n = math.sqrt(x * x + y * y + 1)
    x, y, zc = x / n, y / n, zc / n
    p = math.radians(pitch)
    fwd = zc * math.cos(p) + y * math.sin(p)
    up = zc * math.sin(p) - y * math.cos(p)
    right = x
    yr = math.radians(yaw)
    de = fwd * math.sin(yr) + right * math.cos(yr)
    dn = fwd * math.cos(yr) - right * math.sin(yr)
    t = step
    while t < maxd:
        la, lo = offset(lat, lon, t * de, t * dn)
        zr = z_abs + t * up
        zg = dem.height(la, lo)
        if not math.isfinite(zg):
            return None
        if zr <= zg:
            return t, math.hypot(t * de, t * dn), z_abs - zg
        t += step
    return None