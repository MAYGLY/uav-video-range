"""Расстояние от БВС до точки на земле по ЦМР: луч из камеры (курс, наклон) пересекается с рельефом.
Высота БВС над уровнем моря = высота точки взлёта (по ЦМР или из метаданных) + относительная высота."""
import math
from PIL import Image


class DEM:
    """ЦМР на сетке PixelIsPoint в географических координатах WGS 84."""
    def __init__(self, path):
        with Image.open(path) as image:
            keys = image.tag_v2[34735]
            geo = {keys[i]: keys[i + 3] for i in range(4, len(keys), 4)
                   if keys[i + 1] == 0 and keys[i + 2] == 1}
            if geo.get(2048) != 4326 or geo.get(1025) != 2:
                raise ValueError('Нужен GeoTIFF в EPSG:4326 с PixelIsPoint.')
            self.dx, self.dy = image.tag_v2[33550][:2]
            self.lon0, self.lat0 = image.tag_v2[33922][3:5]
            self.image = image.copy()

    def h(self, lat, lon):
        x = (lon - self.lon0) / self.dx
        y = (self.lat0 - lat) / self.dy
        c, r = math.floor(x), math.floor(y)
        if not (0 <= c < self.image.width - 1 and 0 <= r < self.image.height - 1):
            return math.nan
        values = [self.image.getpixel((c + dc, r + dr)) for dr in (0, 1) for dc in (0, 1)]
        if any(not math.isfinite(h) or h < -1000 for h in values):
            return math.nan
        a, b, c_val, d = values
        fx, fy = x - c, y - r
        return (a * (1 - fx) + b * fx) * (1 - fy) + (c_val * (1 - fx) + d * fx) * fy


R = 6371000.0
def offset(lat, lon, de, dn):
    return lat + math.degrees(dn / R), lon + math.degrees(de / (R * math.cos(math.radians(lat))))
def luch(dem, lat, lon, z_abs, pitch, yaw, step=0.5, maxd=3000):
    """pitch < 0 — вниз. Возвращает (гориз. расстояние, наклонное расстояние, высота земли, lat, lon) или None."""
    if pitch >= -0.5: return None
    tg = math.tan(math.radians(-pitch)); s, c = math.sin(math.radians(yaw)), math.cos(math.radians(yaw))
    d = step
    while d < maxd:
        la, lo = offset(lat, lon, d*s, d*c); zr = z_abs - d*tg; zg = dem.h(la, lo)
        if not math.isfinite(zg): return None
        if zr <= zg:
            return d, math.hypot(d, z_abs - zg), zg, la, lo
        d += step
    return None

def luch_px(dem, lat, lon, z_abs, pitch, yaw, u, v, W, H, f_px, step=0.25, maxd=3000):
    """Луч через пиксель (u,v) кадра W×H (пинхол, f_px), камера с наклоном pitch и курсом yaw (крен 0)."""
    x, y, zc = (u - W/2)/f_px, (v - H/2)/f_px, 1.0
    n = math.sqrt(x*x+y*y+1); x, y, zc = x/n, y/n, zc/n
    p = math.radians(pitch)
    fwd = zc*math.cos(p) + y*math.sin(p)          # горизонтальная составляющая вперёд
    up = zc*math.sin(p) - y*math.cos(p)          # вертикальная (вниз < 0)
    right = x
    yr = math.radians(yaw)
    de = fwd*math.sin(yr) + right*math.cos(yr); dn = fwd*math.cos(yr) - right*math.sin(yr)
    t = step
    while t < maxd:
        la, lo = offset(lat, lon, t*de, t*dn); zr = z_abs + t*up; zg = dem.h(la, lo)
        if not math.isfinite(zg): return None
        if zr <= zg: return t, math.hypot(t*de, t*dn), z_abs - zg
        t += step
    return None
