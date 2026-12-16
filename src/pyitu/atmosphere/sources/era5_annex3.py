"""ITU-R P.835-7 Annex 3 ERA5 1991-2020 climatology reader.

The caller supplies an extracted Part directory containing P.bin, T.bin,
WV.bin and Z.bin. Files are memory-mapped and are never eagerly loaded.
"""
from __future__ import annotations
from pathlib import Path
import hashlib
import numpy as np
from ..fields import AtmosphereMetadata, AtmosphericField, AtmosphericState
from ..interpolation import sample_field
from ..cache import tile_cache_key, save_tile, load_tile

N_LEVEL, N_LAT, N_LON = 138, 721, 1441
MAP_SHAPE = (N_LON, N_LAT, N_LEVEL)  # contiguous order from P.835-7 Annex 3 Eq. (24)
MAP_BYTES = N_LEVEL*N_LAT*N_LON*4
RECOMMENDATION = "https://www.itu.int/rec/R-REC-P.835-7-202408-I/en"

class ERA5Annex3Source:
    """Memory-mapped reader for one P.835-7 Annex 3 period (annual or month).

    Parameters
    ----------
    data_dir:
        Directory containing the four official binary maps.
    period:
        Descriptive period label, e.g. ``"annual"`` or ``"07"``. It does
        not select files; each Part is supplied as its own directory.
    cache_dir:
        Optional persistent cache directory for extracted regional tiles.
    verify_size:
        Check the official map size before memory mapping (recommended).
    """
    def __init__(self, data_dir, *, period="annual", cache_dir=None, verify_size=True):
        self.data_dir = Path(data_dir)
        self.period = str(period)
        self.cache_dir = Path(cache_dir) if cache_dir is not None else None
        self._maps = {}
        for key, filename in (("pressure_total_hpa","P.bin"),("temperature_k","T.bin"),
                              ("water_vapour_density_g_m3","WV.bin"),("altitude_km_amsl","Z.bin")):
            path = self.data_dir / filename
            if not path.is_file():
                raise FileNotFoundError(f"Missing P.835-7 Annex 3 map: {path}")
            if verify_size and path.stat().st_size != MAP_BYTES:
                raise ValueError(f"{filename} has {path.stat().st_size} bytes; expected {MAP_BYTES}")
            self._maps[key] = np.memmap(path, dtype="<f4", mode="r", shape=MAP_SHAPE, order="C")
        self._fingerprint = self._source_fingerprint()

    def _source_fingerprint(self):
        h=hashlib.sha256()
        for name in ("P.bin","T.bin","WV.bin","Z.bin"):
            p=self.data_dir/name; st=p.stat()
            h.update(f"{name}:{st.st_size}:{st.st_mtime_ns}".encode())
        return h.hexdigest()

    @property
    def source_fingerprint(self) -> str:
        """Stable-for-this-source-instance fingerprint used by regional caches.

        The fingerprint combines the four official map names, byte sizes and
        modification timestamps. It is a fast cache identity, not a
        cryptographic checksum of the multi-gigabyte source maps.
        """
        return self._fingerprint

    def metadata(self):
        files = []
        for name in ("P.bin", "T.bin", "WV.bin", "Z.bin"):
            stat = (self.data_dir / name).stat()
            files.append({"name": name, "size_bytes": int(stat.st_size),
                          "mtime_ns": int(stat.st_mtime_ns)})
        return AtmosphereMetadata(
            source_id="itu-r-p835-7-annex3-era5",
            description="ECMWF ERA5 1991-2020 mean climatological vertical profiles",
            period=self.period, reference=RECOMMENDATION,
            latitude_resolution_deg=0.25, longitude_resolution_deg=0.25,
            vertical_levels=N_LEVEL, temporal_kind="climatology",
            provenance={
                "source_fingerprint": self._fingerprint,
                "source_fingerprint_method": "sha256 over source map names, sizes and mtime_ns; identity token, not content checksum",
                "source_files": files,
            })

    @staticmethod
    def _indices(bounds, minimum, maximum, step, margin):
        lo,hi=map(float,bounds)
        if lo>hi: raise ValueError("bounds must be increasing; antimeridian-crossing regions should be split")
        if lo < minimum or hi > maximum: raise ValueError(f"bounds must lie within [{minimum}, {maximum}]")
        i0=max(0,int(np.floor((lo-margin-minimum)/step)))
        i1=min(int(round((maximum-minimum)/step)),int(np.ceil((hi+margin-minimum)/step)))
        if i1-i0<1:
            i0=max(0,min(i0, int(round((maximum-minimum)/step))-1)); i1=i0+1
        return np.arange(i0,i1+1,dtype=int)

    def load_region(self, latitude_bounds, longitude_bounds, *, margin_deg=0.25):
        if margin_deg < 0: raise ValueError("margin_deg must be non-negative")
        ilat=self._indices(latitude_bounds,-90.0,90.0,0.25,margin_deg)
        ilon=self._indices(longitude_bounds,-180.0,180.0,0.25,margin_deg)
        lat=-90.0+ilat*0.25; lon=-180.0+ilon*0.25
        # Map layout is (longitude, latitude, level); materialise only this tile.
        arrays={name:np.asarray(mm[np.ix_(ilon,ilat,np.arange(N_LEVEL))]).transpose(1,0,2).copy()
                for name,mm in self._maps.items()}
        return AtmosphericField(lat,lon,arrays["altitude_km_amsl"],arrays["pressure_total_hpa"],arrays["temperature_k"],arrays["water_vapour_density_g_m3"],self.metadata())

    def load_cached_region(self, latitude_bounds, longitude_bounds, *, margin_deg=0.25):
        if self.cache_dir is None: return self.load_region(latitude_bounds,longitude_bounds,margin_deg=margin_deg)
        key=tile_cache_key(self._fingerprint,latitude_bounds,longitude_bounds,margin_deg)
        path=self.cache_dir/key
        if path.is_dir(): return load_tile(path)
        field=self.load_region(latitude_bounds,longitude_bounds,margin_deg=margin_deg)
        save_tile(field,self.cache_dir,key)
        return load_tile(path)

    def sample(self, latitude_deg, longitude_deg, altitude_km_amsl, *, method="bilinear") -> AtmosphericState:
        if method != "bilinear": raise ValueError("only bilinear horizontal interpolation is currently supported")
        lat,lon,alt=np.broadcast_arrays(np.asarray(latitude_deg,float),np.asarray(longitude_deg,float),np.asarray(altitude_km_amsl,float))
        if np.any((lat < -90)|(lat > 90)) or np.any((lon < -180)|(lon > 180)):
            raise ValueError("latitude/longitude outside Annex 3 grid domain")
        if float(lon.max() - lon.min()) > 180.0:
            raise ValueError("sample positions cross the antimeridian; split them into separate regional batches")
        # Minimal enclosing tile plus one grid cell for interpolation.
        field=self.load_region((float(lat.min()),float(lat.max())),(float(lon.min()),float(lon.max())),margin_deg=0.25)
        return sample_field(field,lat,lon,alt)
