"""Observatory availability: known periods when a site is closed.

The web UI's year view shades these periods, so a target's season can be
read against the months the telescope can actually be used. Only sites with
a known, fixed yearly constraint are listed; any other site gets no shading.

A site is recognised by name (case-insensitive, any alias) or, failing that,
by its coordinates lying within MATCH_RADIUS_KM of the listed ones, so OPD is
found whether it came from a --sitefile, a named custom site in the web UI,
or bare lat/lon.
"""

from datetime import date, datetime, timedelta
import math

MATCH_RADIUS_KM = 5.

# Each closure is ((start month, day), (end month, day), reason). Both ends
# are inclusive; an end earlier in the year than its start wraps past
# 31 December into the next year.
OBSERVATORIES = (
    {'name': 'OPD',
     'aliases': ('opd', 'pico dos dias', 'observatorio do pico dos dias',
                 'observatório do pico dos dias'),
     'lat': -22.5344, 'lon': -45.5825,
     'closures': (((12, 20), (1, 31), 'rainy season'),)},
)


def _distance_km(lat1, lon1, lat2, lon2):
    """Great-circle distance in km (haversine, spherical Earth)."""
    _p1, _p2 = math.radians(lat1), math.radians(lat2)
    _dp = _p2 - _p1
    _dl = math.radians(lon2 - lon1)
    _a = (math.sin(_dp / 2.) ** 2
          + math.cos(_p1) * math.cos(_p2) * math.sin(_dl / 2.) ** 2)
    return 2. * 6371. * math.asin(math.sqrt(min(1., _a)))


def find_observatory(sitename=None, lat=None, lon=None):
    """The OBSERVATORIES entry for a site, or None if it is not listed.

    Matches by name first, then by lat/lon (degrees) within
    MATCH_RADIUS_KM.
    """
    _name = str(sitename or '').strip().lower()
    for _obs in OBSERVATORIES:
        if _name and _name in _obs['aliases']:
            return _obs
    if lat is None or lon is None:
        return None
    for _obs in OBSERVATORIES:
        if _distance_km(lat, lon, _obs['lat'], _obs['lon']) <= MATCH_RADIUS_KM:
            return _obs
    return None


def closure_periods(sitename=None, lat=None, lon=None, years=()):
    """Closed periods of a site that fall in the given calendar years.

    Returns a list of (start, end, label): start and end are datetimes, end
    exclusive (midnight after the last closed day), clipped to each calendar
    year, so a wrapping closure such as 20 Dec - 31 Jan yields its January
    part and its December part within the same year. label reads e.g.
    'OPD closed: rainy season<br>(20 Dec - 31 Jan)'. An unlisted site
    returns [].
    """
    _obs = find_observatory(sitename, lat, lon)
    if _obs is None:
        return []
    _periods = []
    for _year in sorted(set(years)):
        for (_sm, _sd), (_em, _ed), _reason in _obs['closures']:
            _start = date(_year, _sm, _sd)
            _end = date(_year, _em, _ed)
            _label = (f"{_obs['name']} closed: {_reason}<br>"
                      f"({_start:%d %b} - {_end:%d %b})")
            if _end >= _start:
                _spans = [(_start, _end)]
            else:
                _spans = [(date(_year, 1, 1), _end),
                          (_start, date(_year, 12, 31))]
            for _s, _e in _spans:
                _periods.append((
                    datetime.combine(_s, datetime.min.time()),
                    datetime.combine(_e + timedelta(days=1),
                                     datetime.min.time()),
                    _label))
    return _periods
