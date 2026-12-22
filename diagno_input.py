"""Reading and writing of the DIAGNO input file diagno.inp.

VIGIL writes diagno.inp in full: the file provided by the user is only a template, from which only the title and the
barriers to the interpolation (NUMBAR, BARXY) are kept. The template is optional: without it a default title is used.
- weather.py sets the entries that depend on the weather data: CELLZB, NWIND, NUPPER, ZSWIND, GAMMA, TINF, UM, VM;
- run_models.py sets the entries that depend on the computational domain: NX, NY, DXK, DYK, UTMXOR, UTMYOR and the
  radii of influence of the stations (RMIN, RMAX1, RMAX2, RMAX3, R1, R2) and TERRAD, calculated with
  domain_parameters();
- all the other entries have the fixed values of FIXED_PARAMETERS.
The structure of the file is the one read by DIAGNO v1.5.0 (subroutines SETUP and PARM3D): one record per entry, each
with the values followed by a label."""
import math
import os

# Entries with fixed values. IPR are the print flags IPR0-IPR7 (IPR4 = 1 means that the divergence is not printed)
FIXED_PARAMETERS = {
    'TSTART': 0, 'TEND': 2300, 'TINC': 1,  # 24 hourly steps, as provided by weather.py
    'NINTRP': 5,  # Maximum number of stations used for the interpolation in each layer
    'IPR': [-1, -1, -1, -1, 1, -1, -1, -1],  # Only the final wind field is printed in diagno.prt
    'ICALC': 1, 'IOUTD': 0, 'HTFAC': 1.0, 'NITER': 100, 'DIVLIM': 1.0E-9, 'IOBR': 1,
    'I3DCTW': 1,  # Three-dimensional terrain effects (kinematic, slope flows, Froude number)
    'NSMTH': 2,
    'IEXTRP': 2,  # Power-law extrapolation of the surface winds aloft (FEXTRP is not used)
    'FEXTRP': 2.0,
    'CRITFN': 1.0, 'IFRADJ': 1, 'IKINE': 1, 'ALPHA': 0.2,
}
DEFAULT_TITLE = 'VIGIL'
# Lower limit of RMIN (km), the minimum distance used in the inverse-distance weights of the stations
MIN_RMIN = 0.1
# Limits of TERRAD (km), the radius used to find the terrain obstacles; it is at least TERRAD_MIN_CELLS cells
TERRAD_MIN = 0.3
TERRAD_MAX = 1.0
TERRAD_MIN_CELLS = 10


def _numbers(record):
    """Numeric values at the beginning of a record, as read by the list-directed reads of DIAGNO"""
    values = []
    for token in record.replace(',', ' ').split():
        try:
            values.append(float(token))
        except ValueError:
            break
    return values


def default_parameters():
    parameters = {'TITLE': DEFAULT_TITLE, 'BARXY': [], 'GAMMA': [0.0] * 24, 'UM': [0.0] * 24, 'VM': [0.0] * 24,
                  'TINF': 288.15, 'NWIND': 0, 'NUPPER': 0, 'ZSWIND': 10.0, 'CELLZB': [0., 1., 2., 5., 10.],
                  'NX': 1, 'NY': 1, 'DXK': 1.0, 'DYK': 1.0, 'UTMXOR': 0.0, 'UTMYOR': 0.0, 'RMIN': 1.0,
                  'RMAX1': 10.0, 'RMAX2': 10.0, 'RMAX3': 10.0, 'R1': 3.0, 'R2': 5.0, 'TERRAD': 1.0}
    parameters.update(FIXED_PARAMETERS)
    return parameters


def read_diagno_input(diagno_file):
    """Read diagno_file (records in the order read by DIAGNO). Returns a dictionary of the entries; the defaults if
    the file does not exist"""
    parameters = default_parameters()
    if not os.path.isfile(diagno_file):
        return parameters
    with open(diagno_file, 'r', encoding='utf-8-sig', errors='surrogateescape') as diagno:
        records = diagno.read().splitlines()
    if len(records) < 57:
        raise ValueError(diagno_file + ' has ' + str(len(records)) + ' records instead of at least 57')
    title = records[0].strip()
    parameters['TITLE'] = title if title else DEFAULT_TITLE
    values = [_numbers(record) for record in records]
    scalar_records = {1: 'NX', 2: 'NY', 4: 'DXK', 5: 'DYK', 7: 'UTMXOR', 8: 'UTMYOR', 12: 'NWIND', 13: 'NUPPER',
                      14: 'ZSWIND', 15: 'RMIN', 16: 'RMAX1', 17: 'RMAX2', 18: 'RMAX3', 19: 'R1', 20: 'R2',
                      37: 'NUMBAR', 46: 'TERRAD', 47: 'TINF'}
    for i_record, name in scalar_records.items():
        if not values[i_record]:
            raise ValueError('Missing value of ' + name + ' in record ' + str(i_record + 1) + ' of ' + diagno_file)
        parameters[name] = values[i_record][0]
    for name in ('NX', 'NY', 'NWIND', 'NUPPER', 'NUMBAR'):
        parameters[name] = int(parameters[name])
    if values[6]:
        parameters['CELLZB'] = values[6]
    for name, first_record in (('GAMMA', 42), ('UM', 51), ('VM', 54)):
        hourly = values[first_record] + values[first_record + 1] + values[first_record + 2]
        if len(hourly) == 24:
            parameters[name] = hourly
    numbar = parameters.pop('NUMBAR')
    parameters['BARXY'] = [values[57 + i_bar][0:4] for i_bar in range(numbar)
                           if 57 + i_bar < len(values) and len(values[57 + i_bar]) >= 4]
    return parameters


def domain_parameters(nx, ny, dxk, dyk, nupper, station_coordinates=None):
    """Radii of influence of the stations and TERRAD (km) for a domain of nx x ny cells of dxk x dyk km.
    nupper > 0 means NWP data (ERA5, GFS): the stations are a grid point of the model at the vent, which represents the
    flow at large scale, hence R1 is small (the terrain effects calculated by DIAGNO are kept close to the ground) and
    R2 is large (the vertical profile of the model dominates above the first cell). Otherwise the stations are local
    measurements (station_coordinates: list of (x, y) in km): R1 is half the mean distance between nearest stations
    (one fifth of the domain side with one station) and R2 is twice R1. RMAX1, RMAX2 and RMAX3 cover the whole
    domain, so that DIAGNO never stops for the lack of stations (e.g. on the sea)"""
    side = max(nx * dxk, ny * dyk)
    diagonal = math.hypot(nx * dxk, ny * dyk)
    rmin = max(MIN_RMIN, max(dxk, dyk))
    rmax = float(math.ceil(diagonal))
    if nupper > 0:
        r1 = 2 * rmin
        r2 = 2 * side
    else:
        coordinates = station_coordinates or []
        if len(coordinates) >= 2:
            nearest = [min(math.hypot(x1 - x2, y1 - y2) for j2, (x2, y2) in enumerate(coordinates) if j2 != j1)
                       for j1, (x1, y1) in enumerate(coordinates)]
            r1 = 0.5 * sum(nearest) / len(nearest)
        else:
            r1 = 0.2 * side
        r1 = max(r1, 2 * rmin)
        r2 = 2 * r1
    terrad = max(TERRAD_MIN_CELLS * max(dxk, dyk), min(TERRAD_MAX, max(TERRAD_MIN, 0.25 * side)))
    return {'RMIN': round(rmin, 3), 'RMAX1': rmax, 'RMAX2': rmax, 'RMAX3': rmax, 'R1': round(r1, 3),
            'R2': round(r2, 3), 'TERRAD': round(terrad, 3)}


def read_presfc_stations(presfc_file):
    """UTM coordinates (km) of the surface stations listed in presfc.dat"""
    with open(presfc_file, 'r', encoding='utf-8', errors='surrogateescape') as presfc:
        records = presfc.read().splitlines()
    n_stations = int(_numbers(records[0])[0])
    coordinates = []
    for record in records[7:7 + n_stations]:
        fields = record.split()
        coordinates.append((float(fields[1]), float(fields[2])))
    return coordinates


def _fmt(value):
    if isinstance(value, int):
        return str(value)
    return '{:.6g}'.format(value) if abs(value) >= 1e-3 or value == 0 else '{:.3E}'.format(value)


def _hourly(values, label):
    return [''.join('{:8.2f}'.format(value) for value in values[i:i + 8]) + '     ' + label for i in range(0, 24, 8)]


def write_diagno_input(diagno_file, parameters):
    """Write diagno_file with all the entries. NZ is the number of cells of CELLZB, NZPRNT is NZ"""
    p = parameters
    cellzb = sorted(p['CELLZB'])
    nz = len(cellzb) - 1
    ipr = p['IPR']
    records = [p['TITLE'][:20],
               str(int(p['NX'])) + '          NX',
               str(int(p['NY'])) + '          NY',
               str(nz) + '          NZ',
               '{:.6f}'.format(p['DXK']) + '          DXK (km)',
               '{:.6f}'.format(p['DYK']) + '          DYK (km)',
               ' '.join('{:g}.'.format(height) if float(height).is_integer() else '{:g}'.format(height)
                        for height in cellzb) + '  CELLZB(1:NZ+1) (m)',
               '{:.3f}'.format(p['UTMXOR']) + '      UTMXOR (km)',
               '{:.3f}'.format(p['UTMYOR']) + '      UTMYOR (km)',
               '{:04d}'.format(int(p['TSTART'])) + '        TSTART (24-hours: HHMM)',
               '{:04d}'.format(int(p['TEND'])) + '        TEND (24-hours: HHMM)',
               str(int(p['TINC'])) + '          TINC (hours)',
               str(int(p['NWIND'])) + '          NWIND',
               str(int(p['NUPPER'])) + '          NUPPER',
               '{:.2f}'.format(p['ZSWIND']) + '        ZSWIND (m)']
    for name in ('RMIN', 'RMAX1', 'RMAX2', 'RMAX3', 'R1', 'R2'):
        records.append(_fmt(float(p[name])) + '          ' + name + (' (km)'))
    records.append(' '.join([str(int(p['NINTRP']))] * nz) + '  NINTRP')
    records.append(str(nz) + '          NZPRNT')
    for i_pr, value in enumerate(ipr):
        records.append(str(int(value)) + '          IPR' + str(i_pr))
    records += [str(int(p['ICALC'])) + '          ICALC',
                str(int(p['IOUTD'])) + '          IOUTD',
                _fmt(float(p['HTFAC'])) + '          HTFAC',
                str(int(p['NITER'])) + '          NITER',
                '{:.1E}'.format(p['DIVLIM']) + '          DIVLIM',
                str(int(p['IOBR'])) + '          IOBR',
                str(len(p['BARXY'])) + '          NUMBAR',
                str(int(p['I3DCTW'])) + '          I3DCTW',
                str(int(p['NSMTH'])) + '          NSMTH',
                str(int(p['IEXTRP'])) + '          IEXTRP',
                ' '.join([_fmt(float(p['FEXTRP']))] * max(nz - 1, 1)) + '  FEXTRP']
    records += _hourly(p['GAMMA'], 'GAMMA (K/km)')
    records += [_fmt(float(p['CRITFN'])) + '          CRITFN',
                _fmt(float(p['TERRAD'])) + '          TERRAD (km)',
                '{:.1f}'.format(p['TINF']) + '       TINF',
                str(int(p['IFRADJ'])) + '          IFRADJ',
                str(int(p['IKINE'])) + '          IKINE',
                _fmt(float(p['ALPHA'])) + '          ALPHA']
    records += _hourly(p['UM'], 'UM')
    records += _hourly(p['VM'], 'VM')
    for barrier in p['BARXY']:
        records.append(' '.join('{:.3f}'.format(value) for value in barrier) + '  BARXY (km)')
    if not p['BARXY']:
        records.append('           BARXY')
    with open(diagno_file, 'w', encoding='utf-8', errors='surrogateescape') as diagno:
        diagno.write('\n'.join(records) + '\n')
