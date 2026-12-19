"""Регрессионные проверки на синтетических данных. Запуск python -m unittest."""
import math
import csv
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import extract_video_range as m
from terrain_raycast import raycast

class Flat:
    def height(self,lat,lon):
        return 0.

class Tests(unittest.TestCase):
    def test_packet(self):
        out=[]
        self.assertTrue(m.decode(bytes.fromhex('42 03 30 e5 05 4a 04 60 e8 88 08'),'',out))
        self.assertEqual(m.angle(dict(out),'.8.6'),-37.1)
        self.assertEqual(dict(out)['.9.12'],132200)
        self.assertFalse(m.decode(bytes.fromhex('42 03 30'),'',[]))

    def test_plane(self):
        self.assertAlmostEqual(raycast(Flat(),0,0,100,-45,0)[1],2**.5*100,delta=.51)
        self.assertIsNone(raycast(Flat(),0,0,100,0,0))

    def test_nadir(self):
        self.assertEqual(raycast(Flat(), 58, 50, 80, -90, 12), (0.,80.,0.,58,50))
        self.assertIsNone(raycast(Flat(), 58, 50, -1, -90, 12))
        self.assertIsNone(raycast(Flat(), 58, 50, 80, -180, 0))

    def test_after_nadir(self):
        for pitch in [-90.3,-95.1,-111.9,-120]:
            x=raycast(Flat(),58,50,80,pitch,0)
            self.assertLess(x[3],58)
            self.assertEqual(x,raycast(Flat(),58,50,80,-180-pitch,180))
            self.assertAlmostEqual(x[1],80/math.sin(math.radians(-pitch)),delta=0.5)
        row=self.simulate({'.6.6':100000,'.9.12':100000,'.8.6':1999})
        self.assertGreater(float(row['гориз_расстояние_м']),0)
        self.assertLess(float(row['цель_широта']),0)

    def simulate(self,extra,offsets=(-5,0)):
        packet={'.6.4':0.,'.6.5':0.,'.8.6':899,'.8.8':0,**extra}
        def inject(b,path,pairs):
            pairs.extend(packet.items())
            return True
        streams='{"streams":[{"index":1,"codec_tag_string":"djmd"}]}'
        with tempfile.TemporaryDirectory() as tmp, patch.object(m,'run',side_effect=[streams,'0,1,0']), patch.object(m,'decode',inject), patch.object(m,'load_tile',return_value=Flat()):
            file=Path(tmp)/'demo_T.MP4'
            file.write_bytes(b'x')
            m.process_video(file,dem_dir=Path(tmp),height_offset=offsets[0],fabdem_offset=offsets[1],extended=True)
            with next(Path(tmp).glob('*.csv')).open(encoding='utf-8-sig') as f:
                return next(csv.DictReader(f,delimiter=';'))

    def test_original_csv_and_repeat_run(self):
        streams = '{"streams":[{"index":1,"codec_tag_string":"djmd"}]}'
        packet = {'.6.4':0., '.6.5':0., '.8.6':899, '.8.8':0, '.6.6':100000, '.9.12':132234}
        def inject(data, path, pairs):
            pairs.extend(packet.items())
            return True
        with tempfile.TemporaryDirectory() as tmp, patch.object(m, 'decode', inject), \
                patch.object(m, 'run', side_effect=[streams,'0,1,0']*2):
            video = Path(tmp)/'demo_W.MP4'
            video.write_bytes(b'x')
            for _ in range(2):
                m.process_video(video)
            out = video.with_name('demo_W_дальномер.csv')
            with out.open(encoding='utf-8-sig') as f:
                rows = list(csv.reader(f, delimiter=';'))
            self.assertEqual(len(rows), 2)
            self.assertEqual(len(rows[0]), 15)
            self.assertEqual(len(rows[1]), 15)
            self.assertEqual(rows[0][-2:], ['ЦМР_м','разница_проц'])
            self.assertEqual(rows[1][7], '132.2')

    def test_original_tile_priority(self):
        with tempfile.TemporaryDirectory() as tmp, patch('terrain_raycast.DEM', side_effect=lambda f: f):
            root = Path(tmp)
            fab = root/'N58E050_FABDEM_V1-2.tif'
            glo = root/'Copernicus_DSM_COG_10_N58_00_E050_00_DEM.tif'
            fab.touch()
            self.assertEqual(m.load_tile(root,58,50), fab)
            self.assertIsNone(m.load_tile(root,58,50,'GLO30'))
            glo.touch()
            m.load_tile.cache_clear()
            self.assertEqual(m.load_tile(root,58,50), glo)
            self.assertEqual(m.load_tile(root,58,50,'FABDEM'), fab)

    def test_altitude_missing(self):
        row=self.simulate({'.9.12':132200})
        self.assertEqual(row['высота_абс_м'],'')
        self.assertEqual(row['GLO30_м'],'')
        self.assertEqual(row['FABDEM_м'],'')
        self.assertEqual(row['дальномер_м'],'132.2')

    def test_return_status(self):
        for value,status in [(None,'нет поля'),(0,'ноль'),(4999,'вне диапазона'),(1200001,'вне диапазона')]:
            row=self.simulate({'.6.6':100000,**({} if value is None else {'.9.12':value})})
            self.assertEqual(row['статус_дальномера'],status)
            self.assertEqual(row['GLO30_проц'],'')
            self.assertTrue(row['GLO30_м'])
            self.assertEqual(row['дальномер_м'],'' if value is None else str(value/1000))

    def test_model_offsets_and_precision(self):
        v={'.6.6':100000,'.9.12':132234}
        row=self.simulate(v)
        self.assertLess(float(row['GLO30_м']),float(row['FABDEM_м']))
        self.assertAlmostEqual(float(row['GLO30_проц']),100*(float(row['GLO30_м'])/132.234-1))
        self.assertEqual(self.simulate(v,(-5,None))['FABDEM_м'],'')
        self.assertEqual(self.simulate(v,(None,0))['GLO30_м'],'')

if __name__=='__main__':
    unittest.main()
