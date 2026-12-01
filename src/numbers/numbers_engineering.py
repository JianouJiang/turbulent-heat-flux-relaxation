"""Measured heater geometry, matched DNS amplitudes and the two solver safeguards."""
from math import log10

SOURCE = 'engineering_inputs.json'
def power(value):
    return '10^{' + str(int(log10(value))) + '}'

ENTRIES = [dict(name=name, file=SOURCE, key=key, fmt=fmt) for name,key,fmt in (
    ('nEngWidth','apparatus/width_mm','{:d}'),
    ('nEngGap','apparatus/clear_gap_mm','{:d}'),
    ('nEngHeight','apparatus/full_height_mm','{:.2f}'),
    ('nEngPitch','apparatus/pitch_mm','{:d}'),
    ('nEngKh','apparatus/kh','{:.3f}'),
    ('nEngPlateSpread','apparatus/plate_spread_limit_K','{:.1f}'),
    ('nEngHeaters','apparatus/heaters','{:d}'),
    ('nEngConst','dns/constant_ratio','{:.2f}'),
    ('nEngProfiles','dns/profile_ratio','{:.2f}'),
    ('nModRateFloor','modulated_rate_floor',power),
    ('nUniformShearFloor','uniform_shear_floor',power),
)]
