import datetime
from random import sample
from pathos.multiprocessing import ThreadingPool
from shutil import copy, rmtree
import os
import utm
import argparse
import pandas as pd
import re
import sys
import threading
import time
import urllib.request
from diagno_input import read_diagno_input, write_diagno_input, FIXED_PARAMETERS

# ERA5 downloads from the Copernicus Climate Data Store (CDS). The CDS runs at most 10 requests of each user at the
# same time (web interface, API and Toolbox together; the value can change, see
# https://cds.climate.copernicus.eu/live/limits) and queues the others. At most ERA5_MAX_SIMULTANEOUS_REQUESTS
# requests are sent at the same time, whatever the number of processes (-N), to leave room for other downloads with the
# same account. Long queues make network errors and timeouts more likely, hence each failed download is attempted
# again up to ERA5_DOWNLOAD_ATTEMPTS times, waiting ERA5_RETRY_WAIT_SECONDS * attempt seconds in between
ERA5_MAX_SIMULTANEOUS_REQUESTS = 4
ERA5_DOWNLOAD_ATTEMPTS = 5
ERA5_RETRY_WAIT_SECONDS = 60
era5_semaphore = threading.Semaphore(ERA5_MAX_SIMULTANEOUS_REQUESTS)
# Seconds to wait between two attempts of re-elaborating the days whose weather data processing failed
REELABORATION_WAIT_SECONDS = 120


def write_weather_log(message):
    with open('log_weather.txt', 'a+', encoding='utf-8', errors='surrogateescape') as log_file:
        log_file.write(datetime.datetime.strftime(datetime.datetime.utcnow(), '%Y-%m-%d-%H:%M:%S') + ' ' + message +
                       '\n')


def is_valid_grib(grib_file):
    try:
        with open(grib_file, 'rb') as grib:
            return grib.read(4) == b'GRIB'
    except OSError:
        return False


def era5_download(dataset, request, grib_file):
    """Download the ERA5 data of request into grib_file. Returns True if the file has been downloaded"""
    import cdsapi

    if is_valid_grib(grib_file):
        print('File ' + grib_file + ' already downloaded')
        return True
    part_file = grib_file + '.part'  # Not to leave an incomplete grib_file if the download is interrupted
    for attempt in range(1, ERA5_DOWNLOAD_ATTEMPTS + 1):
        try:
            with era5_semaphore:
                c = cdsapi.Client(verify=False)
                c.retrieve(dataset, request, part_file)
            if not is_valid_grib(part_file):
                raise ValueError('the downloaded file is not a GRIB file')
            os.replace(part_file, grib_file)
            return True
        except Exception as error:
            message = 'Attempt ' + str(attempt) + ' of ' + str(ERA5_DOWNLOAD_ATTEMPTS) + ' to download ' + \
                      grib_file + ' from ' + dataset + ' failed: ' + repr(error)
            print(message)
            write_weather_log(message)
            try:
                os.remove(part_file)
            except OSError:
                pass
            if attempt < ERA5_DOWNLOAD_ATTEMPTS:
                time.sleep(ERA5_RETRY_WAIT_SECONDS * attempt)
    return False


# Limits for GAMMA, the vertical temperature gradient dT/dz passed to DIAGNO (K/km). As in the DWM manual, it is
# negative when temperature decreases with height and positive in case of inversion. DIAGNO computes the potential
# temperature gradient as GAMMA + 10 K/km, hence -10 K/km is a neutral atmosphere (no Froude number blocking)
GAMMA_MIN = -10.0  # Dry adiabatic
GAMMA_MAX = 10.0  # Strong inversion

# Boundaries of the vertical cells of DIAGNO (CELLZB, m above the ground), written in diagno.inp and preupr.dat
DIAGNO_CELLZB = [0., 1., 2., 5., 10., 20., 50., 100., 250., 500.]
# GAMMA from NWP data (ERA5, GFS) is the temperature gradient between 2 m (T2m) and this height above the ground,
# i.e. the top of the DIAGNO grid, so that it is representative of the layer where DIAGNO calculates the wind
GAMMA_LAYER_TOP = DIAGNO_CELLZB[-1]
# GAMMA from weather stations is the temperature gradient along the elevation of the stations (linear regression of
# the air temperature against the elevation) when at least two stations with valid data are available and their
# elevations differ by at least this value (m). Otherwise it is calculated from the air and soil temperatures
MIN_STATION_ELEVATION_RANGE = 100.0
# Exponent of the power law used below 10 m above the ground (the same used by DIAGNO over land)
WIND_PROFILE_EXPONENT = 0.143
# Height (m above the ground) of the surface wind of ERA5 and GFS
NWP_SURFACE_WIND_HEIGHT = 10.0
# Levels (m above the ground) added below NWP_SURFACE_WIND_HEIGHT to the NWP vertical profiles in preupr.dat, with the
# wind of NWP_SURFACE_WIND_HEIGHT and the power law, so that all the DIAGNO cells above the first one have upper-air
# data. NWP_SURFACE_WIND_HEIGHT is added to the profile as well
NWP_LOW_LEVELS = [1, 2, 5]
# Maximum number of pressure levels of the NWP vertical profiles written in preupr.dat
N_PRESSURE_LEVELS = 15
# Maximum wind speed (m/s) accepted by preupr
MAX_PREUPR_WIND_SPEED = 50.0
# If True, the surface winds (NWP 10 m wind or weather stations) and the domain-mean wind (UM, VM) are brought from
# their measurement height to the centre of the first DIAGNO cell with the power law, and ZSWIND is set to that height.
# DIAGNO assigns the surface winds to the first cell and uses ZSWIND only to extrapolate them aloft
SCALE_SURFACE_WIND = True


def diagno_surface_height():
    """Height (m above the ground) of the centre of the first DIAGNO cell"""
    return 0.5 * (DIAGNO_CELLZB[0] + DIAGNO_CELLZB[1])


def power_law_factor(height_from, height_to):
    """Factor to bring a wind speed from height_from to height_to (m above the ground) with the power law"""
    if height_from <= 0 or height_to <= 0:
        return 1.0
    return (height_to / height_from) ** WIND_PROFILE_EXPONENT


def surface_wind_factor(measurement_height):
    """Factor applied to a surface wind measured at measurement_height (m) before passing it to DIAGNO"""
    if SCALE_SURFACE_WIND:
        return power_law_factor(measurement_height, diagno_surface_height())
    return 1.0


def diagno_zswind(measurement_height):
    """ZSWIND of diagno.inp, i.e. the height of the surface winds passed to DIAGNO"""
    if SCALE_SURFACE_WIND:
        return diagno_surface_height()
    return measurement_height


def limit_gamma(gamma_value):
    return min(max(gamma_value, GAMMA_MIN), GAMMA_MAX)


def wind_components(speed, direction):
    """Eastward and northward components of a wind blowing from direction (degrees clockwise from North)"""
    from math import radians, sin, cos
    return -speed * sin(radians(direction)), -speed * cos(radians(direction))


def wind_speed_direction(u, v):
    """Speed and direction the wind blows from (degrees clockwise from North, 0-360) of the components u, v"""
    from math import atan2, degrees
    return (u ** 2 + v ** 2) ** 0.5, (degrees(atan2(u, v)) + 180.0) % 360.0


def read_topography(topography_file):
    """Read a Golden Surfer ASCII grid (DSAA). Returns nx, ny, xmin, xmax, ymin, ymax and the rows of elevations, from
    the southernmost one"""
    with open(topography_file, 'r', encoding='utf-8', errors='surrogateescape') as grd:
        tokens = grd.read().split()
    if not tokens or tokens[0] != 'DSAA':
        raise ValueError(topography_file + ' is not a Golden Surfer ASCII grid')
    nx, ny = int(tokens[1]), int(tokens[2])
    xmin, xmax, ymin, ymax = (float(token) for token in tokens[3:7])
    values = [float(token) for token in tokens[9:9 + nx * ny]]
    rows = [values[j * nx:(j + 1) * nx] for j in range(ny)]
    return nx, ny, xmin, xmax, ymin, ymax, rows


def topography_elevation(topography, x, y):
    """Elevation (m) of the topography at the UTM coordinates x, y (m), bilinearly interpolated. None if outside"""
    nx, ny, xmin, xmax, ymin, ymax, rows = topography
    if not (xmin <= x <= xmax and ymin <= y <= ymax) or nx < 2 or ny < 2:
        return None
    fx = (x - xmin) / (xmax - xmin) * (nx - 1)
    fy = (y - ymin) / (ymax - ymin) * (ny - 1)
    i = min(int(fx), nx - 2)
    j = min(int(fy), ny - 2)
    wx = fx - i
    wy = fy - j
    return ((1 - wx) * (1 - wy) * rows[j][i] + wx * (1 - wy) * rows[j][i + 1] + (1 - wx) * wy * rows[j + 1][i] +
            wx * wy * rows[j + 1][i + 1])


def lapse_rate(elevations, temperatures):
    """Slope (K/km) of the linear regression of temperatures against elevations (m)"""
    n = len(elevations)
    z_mean = sum(elevations) / n
    t_mean = sum(temperatures) / n
    sum_zz = sum((z - z_mean) ** 2 for z in elevations)
    sum_zt = sum((z - z_mean) * (t - t_mean) for z, t in zip(elevations, temperatures))
    return sum_zt / sum_zz * 1000.0


def update_diagno_input(diagno_file, nwind, nupper, zswind, gamma_values, tinf_value, um_values, vm_values):
    """Write diagno_file in full (see diagno_input.py) with the vertical cells, the number of surface and upper-air
    stations, the height of the surface winds, the hourly GAMMA, UM and VM and TINF. diagno_file, if it exists, is
    used as a template: only its title and barriers are kept, while the domain is written later by run_models.py and
    the other entries have the values set by VIGIL"""
    for label, values in (('GAMMA', gamma_values), ('UM', um_values), ('VM', vm_values)):
        if len(values) != 24:
            raise ValueError(str(len(values)) + ' hourly values of ' + label + ' instead of 24')
    parameters = read_diagno_input(diagno_file)
    parameters.update(FIXED_PARAMETERS)
    parameters.update({'CELLZB': list(DIAGNO_CELLZB), 'NWIND': nwind, 'NUPPER': nupper, 'ZSWIND': zswind,
                       'GAMMA': list(gamma_values), 'TINF': tinf_value, 'UM': list(um_values),
                       'VM': list(vm_values)})
    write_diagno_input(diagno_file, parameters)


# Eruption Source Parameter (ESP) database of the British Geological Survey (https://webapps.bgs.ac.uk/esp/): the
# file downloaded with the "All ESP data" button. Its name contains the version and date of the database, which are
# read from the script of the web page so that the latest file is used; ESP_FILE_URL is used if that fails
ESP_PAGE_SCRIPT_URL = 'https://webapps.bgs.ac.uk/esp/js/esp3.download.js'
ESP_FILE_URL = 'https://webapps.bgs.ac.uk/esp/data/eruption-source-parameter-items.v1.2.2025-07-28.csv'
SMITHSONIAN_URL = 'https://volcano.si.edu/database/list_volcano_holocene_excel.cfm'


def esp_file_url():
    """URL of the latest ESP file, as built by the "All ESP data" button of the web page"""
    try:
        with urllib.request.urlopen(ESP_PAGE_SCRIPT_URL, timeout=60) as response:
            script = response.read().decode('utf-8', errors='replace')
        version = re.search(r'downloadVersion\s*=\s*"([^"]+)"', script).group(1)
        datestamp = re.search(r'downloadDatestamp\s*=\s*"([^"]+)"', script).group(1)
        return 'https://webapps.bgs.ac.uk/esp/data/eruption-source-parameter-items.' + version + '.' + \
            datestamp + '.csv'
    except Exception:
        return ESP_FILE_URL


def get_volcano_info(volc_id):
    """Latitude, longitude and elevation (m) of the volcano with Smithsonian ID volc_id, from the ESP database of the
    British Geological Survey or, for the values not found there, from the Smithsonian Institution database.
    Return a dictionary with keys 'latitude', 'longitude', 'elevation'; the values not found are None"""
    info = {'latitude': None, 'longitude': None, 'elevation': None}
    url = esp_file_url()
    try:
        database = pd.read_csv(url, encoding='utf-8-sig')
        volcano = database[pd.to_numeric(database['SMITHSONIAN_ID'], errors='coerce') == volc_id]
        if volcano.empty:
            print('Volcano ID ' + str(volc_id) + ' not found in the ESP database')
        else:
            for key, column in (('latitude', 'LATITUDE'), ('longitude', 'LONGITUDE'), ('elevation', 'ELEVATION_M')):
                value = volcano[column].iloc[0]
                if pd.notna(value):
                    info[key] = float(value)
            if info['elevation'] is None:
                print('Elevation of volcano ' + str(volc_id) + ' not available in the ESP database')
    except Exception as e:
        print('Unable to read the ESP database (' + url + '): ' + str(e))
    if None in info.values():
        print('Retrieving information from the Smithsonian Institution database')
        try:
            with urllib.request.urlopen(SMITHSONIAN_URL, timeout=120) as response:
                gvp_data = response.read().decode('utf-8', errors='replace')
            url_volc_id = '"https://volcano.si.edu/volcano.cfm?vn=' + str(volc_id) + '"'
            for line in gvp_data.splitlines():
                if url_volc_id in line:
                    data_to_read = line.split(url_volc_id)[1].split('</Data></Cell><Cell>')
                    for key, cell in (('latitude', 9), ('longitude', 10), ('elevation', 11)):
                        if info[key] is None:
                            info[key] = float(data_to_read[cell].split('<Data ss:Type="Number">')[1])
                    break
            else:
                print('Volcano ID ' + str(volc_id) + ' not found in the Smithsonian Institution database')
        except Exception as e:
            print('Unable to read the Smithsonian Institution database: ' + str(e))
    return info


def read_arguments():
    parser = argparse.ArgumentParser(description='Input data', 
                                     formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument('-M', '--mode', required=True, default=argparse.SUPPRESS,
                        help='Mandatory. Possible options: reanalysis, forecast, inversion. If reanalysis or '
                        'inversion, either ERA5 or WST options should be on. \n If forecast, GFS data will be '
                        'downloaded and processed')
    parser.add_argument('-RT', '--run_type', default='new', help='Specify if the simulation is a new one or a restart. '
                        'Possible options are: new, restart')
    parser.add_argument('-CS', '--continuous_simulation', default='False', help='Specify if the simulation is '
                        'continuous between the specified start and end dates. Possible options are True or False')
    parser.add_argument('-S', '--start_date', default=999, help='Start date of the sampling period. Format: DD/MM/YYYY')
    parser.add_argument('-E', '--end_date', default=999, help='Start date of the sampling period. Format: DD/MM/YYYY')
    parser.add_argument('-SY', '--sampled_years', default='', help='Specify years to sample from the time interval')
    parser.add_argument('-SM', '--sampled_months', default='', help='Specify months to sample from the time interval')
    parser.add_argument('-SD', '--sampled_days', default='', help='Specify days to sample from the time interval')
    parser.add_argument('-V', '--volc', default=999, help='This is the volcano ID based on the Smithsonian Institute '
                        'IDs')
    parser.add_argument('-LAT', '--lat', default=999, help='Volcano latitude')
    parser.add_argument('-LON', '--lon', default=999, help='Volcano longitude')
    parser.add_argument('-EL', '--elev', default=999, help='Volcano elevation')
    parser.add_argument('-NS', '--samples', default=1, help='Number of days to sample')
    parser.add_argument('-ERA5', '--era5', default='False', help='True: Use ERA5 reanalysis. False: Do not use ERA5 '
                        'reanalysis')
    parser.add_argument('-WRF', '--wrf', default='False', help='True: Use WRF data for any mode. '
                                                               'False: Do not use WRF data')
    parser.add_argument('-WST', '--station', default='False', help='True: Use weather station data. False: Do not use '
                        'weather station data',)
    parser.add_argument('-N', '--nproc', default=1, help='Maximum number of allowed simultaneous processes')
    parser.add_argument('-TD', '--twodee', default='off', help='on or off, to prepare additional weather data files '
                        'for Twodee.')
    parser.add_argument('-DG', '--disgas', default='off', help='on or off, to run Disgas')
    args = parser.parse_args()
    mode_in = args.mode
    run_type_in = args.run_type
    continuous_simulation_in = args.continuous_simulation
    start_date = args.start_date
    end_date = args.end_date
    sampled_years_input = args.sampled_years
    sampled_months_input = args.sampled_months
    sampled_days_input = args.sampled_days
    volc_id = int(args.volc)
    volc_lat_in = float(args.lat)
    volc_lon_in = float(args.lon)
    elevation_in = float(args.elev)
    era5_on_in = args.era5
    wrf_on_in = args.wrf
    weather_station_on_in = args.station
    nproc = args.nproc
    twodee = args.twodee
    disgas = args.disgas
    mode_in = mode_in.lower()
    if mode_in != 'reanalysis' and mode_in != 'forecast' and mode_in != 'inversion':
        print('ERROR. Wrong value for variable -M --mode')
        sys.exit()
    run_type_in = run_type_in.lower()
    if run_type_in != 'new' and run_type_in != 'restart':
        print('ERROR. Please provide a valid entry for -RT --run_type')
    if continuous_simulation_in.lower() == 'true':
        continuous_simulation_in = True
    elif continuous_simulation_in.lower() == 'false':
        continuous_simulation_in = False
    else:
        print('ERROR. Wrong value for variable -CS --continuous_simulation')
        sys.exit()
    if mode_in == 'inversion':
        continuous_simulation_in = True
    if era5_on_in.lower() == 'true':
        era5_on_in = True
    elif era5_on_in.lower() == 'false':
        era5_on_in = False
    else:
        print('ERROR. Wrong value for variable -ERA5 --ERA5')
        sys.exit()
    if wrf_on_in.lower() == 'true':
        wrf_on_in = True
    elif wrf_on_in.lower() == 'false':
        wrf_on_in = False
    else:
        print('ERROR. Wrong value for variable -WRF --WRF')
        sys.exit()
    if weather_station_on_in.lower() == 'true':
        weather_station_on_in = True
    elif weather_station_on_in.lower() == 'false':
        weather_station_on_in = False
    else:
        print('ERROR. Wrong value for variable --station')
        sys.exit()
    if mode_in == 'reanalysis' or mode_in == 'inversion':
        if not era5_on_in and not weather_station_on_in and not wrf_on_in:
            print('ERROR. Either ERA5, WRF or weather station data should be activated in reanalysis mode')
            sys.exit()
    elif mode_in == 'forecast':
        if era5_on_in:
            print('WARNING. ERA5 data cannot be used in forecast mode. Turning ERA5 off')
            era5_on_in = False
        if weather_station_on_in:
            print('WARNING. Weather station data cannot be used in forecast mode. Turning weather stations off')
            weather_station_on_in = False
    if weather_station_on_in and (era5_on_in or wrf_on_in):
        print('ERROR. It is currently not possible to use both reanalysis and weather station data')
        sys.exit()
    if era5_on_in and wrf_on_in:
        print('ERROR. It is not possible to use both ERA5 and WRF reanalysis data')
        sys.exit()
    if 999 in (volc_lat_in, volc_lon_in, elevation_in):
        # Retrieve the missing volcano information (latitude, longitude, elevation) from the volcano ID. The values
        # provided with -LAT, -LON and -EL are kept
        if volc_id == 999:
            print('ERROR. Please provide the volcano ID (-V --volc) or its latitude, longitude and elevation '
                  '(-LAT, -LON, -EL)')
            sys.exit()
        volcano_info = get_volcano_info(volc_id)
        if volc_lat_in == 999:
            volc_lat_in = volcano_info['latitude']
        if volc_lon_in == 999:
            volc_lon_in = volcano_info['longitude']
        if elevation_in == 999:
            elevation_in = volcano_info['elevation']
        missing = [name for name, value in (('latitude', volc_lat_in), ('longitude', volc_lon_in),
                                            ('elevation', elevation_in)) if value is None or value == 999]
        if missing:
            print('ERROR. Unable to retrieve the ' + ', '.join(missing) + ' of volcano ' + str(volc_id) +
                  ' from the ESP and Smithsonian databases. Please provide it with -LAT, -LON, -EL')
            sys.exit()
        print('Volcano ' + str(volc_id) + ': latitude ' + str(volc_lat_in) + ', longitude ' + str(volc_lon_in) +
              ', elevation ' + str(elevation_in) + ' m')
    sampled_days_in = []
    sampled_months_in = []
    sampled_years_in = []
    if not continuous_simulation_in:
        if sampled_days_input != '':
            sampled_days_in = sampled_days_input.split(',')
            for sampled_day_in in sampled_days_in:
                try:
                    datetime.datetime.strptime(sampled_day_in, '%d')
                except ValueError:
                    print('ERROR. Please provide a valid entry for -SD --sampled_days')
                    sys.exit()
        if sampled_months_input != '':
            sampled_months_in = sampled_months_input.split(',')
            for sampled_month_in in sampled_months_in:
                try:
                    datetime.datetime.strptime(sampled_month_in, '%m')
                except ValueError:
                    print('ERROR. Please provide a valid entry for -SM --sampled_months')
                    sys.exit()
        if sampled_years_input != '':
            sampled_years_in = sampled_years_input.split(',')
            for sampled_year_in in sampled_years_in:
                try:
                    datetime.datetime.strptime(sampled_year_in, '%Y')
                except ValueError:
                    print('ERROR. Please provide a valid entry for -SY --sampled_years')
                    sys.exit()
    try:
        max_number_processes_in = int(nproc)
    except ValueError:
        print('Please provide a valid number for the maximum number of process')
        sys.exit()
    out_utm = utm.from_latlon(volc_lat_in, volc_lon_in)
    easting_in = out_utm[0]
    northing_in = out_utm[1]
    # Check location is inside the topography
    topography_file = os.path.join(root, 'topography.grd')
    with open(topography_file, 'r') as topography:
        topography_content = topography.readlines()
    x0 = float(topography_content[2].split(' ')[0])
    xf = float(topography_content[2].split(' ')[1])
    y0 = float(topography_content[3].split(' ')[0])
    yf = float(topography_content[3].split(' ')[1])
    if easting_in <= x0 or easting_in >= xf or northing_in <= y0 or northing_in >= yf:
        print('Warning. Weather data location outside the domain of the topography file. '
              'Moving the location to the centre of the domain')
        easting_in = (x0 + xf) / 2
        northing_in = (y0 + yf) / 2
    try:
        start_date = start_date.split('/')
        stop_date = end_date.split('/')
        d_start_s = start_date[0]
        mo_start_s = start_date[1]
        y_start_s = start_date[2]
        d_stop_s = stop_date[0]
        mo_stop_s = stop_date[1]
        y_stop_s = stop_date[2]
        analysis_start_in = y_start_s + mo_start_s + d_start_s
        analysis_stop_in = y_stop_s + mo_stop_s + d_stop_s
        time_start_in = datetime.datetime(int(y_start_s), int(mo_start_s), int(d_start_s))
        time_stop_in = datetime.datetime(int(y_stop_s), int(mo_stop_s), int(d_stop_s))
    except IndexError:
        print('Unable to process start and end date')
        print('Please ensure the dates are provided in the format DD/MM/YYYY (e.g. 23/06/2018)')
        sys.exit()
    if not continuous_simulation_in:
        try:
            nsamples_in = int(args.samples)
        except ValueError:
            print('ERROR. Wrong entry for variable -NS --samples')
            sys.exit()
    else:
        nsamples_in = (time_stop_in - time_start_in).days + 1
        run_type_in = 'restart'
    if twodee.lower() == 'on':
        twodee_on_in = True
    elif twodee.lower() == 'off':
        twodee_on_in = False
    else:
        print('Please provide a valid entry for the variable -TD --twodee')
        sys.exit()
    if disgas.lower() == 'on':
        disgas_on_in = True
    elif disgas.lower() == 'off':
        disgas_on_in = False
    else:
        print('Please provide a valid entry for the variable -DG --disgas')
        sys.exit()
    return (
        mode_in,
        run_type_in,
        continuous_simulation_in,
        nsamples_in,
        time_start_in,
        time_stop_in,
        analysis_start_in,
        analysis_stop_in,
        era5_on_in,
        wrf_on_in,
        weather_station_on_in,
        elevation_in,
        volc_lat_in,
        volc_lon_in,
        easting_in,
        northing_in,
        max_number_processes_in,
        twodee_on_in,
        disgas_on_in,
        sampled_years_in,
        sampled_months_in,
        sampled_days_in,
    )


def automatic_weather(analysis_start_in):
    def era5_retrieve(lon_source, lat_source, retrieved_day):
        def era5_request_pressure(folder_grib, year_pl, month_pl, day_pl):
            print('Downloading file from ERA5 database')
            grib_file = os.path.join(folder_grib, 'pressure_levels.grib')
            try:
                dataset = 'reanalysis-era5-pressure-levels'
                print('Retrieving pressure-levels data')
                request = {
                        'pressure_level': [
                            '1',
                            '2',
                            '3',
                            '5',
                            '7',
                            '10',
                            '20',
                            '30',
                            '50',
                            '70',
                            '100',
                            '125',
                            '150',
                            '175',
                            '200',
                            '225',
                            '250',
                            '300',
                            '350',
                            '400',
                            '450',
                            '500',
                            '550',
                            '600',
                            '650',
                            '700',
                            '750',
                            '775',
                            '800',
                            '825',
                            '850',
                            '875',
                            '900',
                            '925',
                            '950',
                            '975',
                            '1000',
                        ],
                        'variable': [
                            'geopotential',
                            'u_component_of_wind',
                            'v_component_of_wind',
                            'temperature',
                        ],
                        'time': [
                            '00:00',
                            '01:00',
                            '02:00',
                            '03:00',
                            '04:00',
                            '05:00',
                            '06:00',
                            '07:00',
                            '08:00',
                            '09:00',
                            '10:00',
                            '11:00',
                            '12:00',
                            '13:00',
                            '14:00',
                            '15:00',
                            '16:00',
                            '17:00',
                            '18:00',
                            '19:00',
                            '20:00',
                            '21:00',
                            '22:00',
                            '23:00',
                        ],
                        'product_type': 'reanalysis',
                        'year': [year_pl],
                        'day': [day_pl],
                        'month': [month_pl],
                        'area': area,
                        'data_format': 'grib',
                        "download_format": "unarchived"
                    }
                check_pl_era5 = 1 if era5_download(dataset, request, grib_file) else 0
            except Exception as error:
                print('Unable to retrieve ERA5 pressure level data: ' + repr(error))
                check_pl_era5 = 0
            return check_pl_era5

        def era5_request_single(folder_grib, year_sl, month_sl, day_sl):
            print('Downloading file from ERA5 database')
            grib_file = os.path.join(folder_grib, 'surface.grib')
            try:
                dataset = 'reanalysis-era5-single-levels'
                print('Retrieving single levels data')
                request = {
                        'variable': [
                            '10m_u_component_of_wind',
                            '10m_v_component_of_wind',
                            '2m_temperature',
                            'soil_temperature_level_1',
                            'surface_pressure',
                        ],
                        'time': [
                            '00:00',
                            '01:00',
                            '02:00',
                            '03:00',
                            '04:00',
                            '05:00',
                            '06:00',
                            '07:00',
                            '08:00',
                            '09:00',
                            '10:00',
                            '11:00',
                            '12:00',
                            '13:00',
                            '14:00',
                            '15:00',
                            '16:00',
                            '17:00',
                            '18:00',
                            '19:00',
                            '20:00',
                            '21:00',
                            '22:00',
                            '23:00',
                        ],
                        'product_type': 'reanalysis',
                        'year': [year_sl],
                        'day': [day_sl],
                        'month': [month_sl],
                        'area': area,
                        'data_format': 'grib',
                    }
                check_sl_era5 = 1 if era5_download(dataset, request, grib_file) else 0
            except Exception as error:
                print('Unable to retrieve ERA5 single level data: ' + repr(error))
                check_sl_era5 = 0
            return check_sl_era5

        retrieved_day_s = str(retrieved_day)
        try:
            year_retday = retrieved_day_s[0:4]
            month_retday = retrieved_day_s[5:7]
            day_retday = retrieved_day_s[8:10]
            data_folder_era5 = os.path.join(simulations, year_retday + month_retday + day_retday)
            slon_source = str(lon_source)
            slat_source = str(lat_source)
            date_bis = year_retday + month_retday + day_retday
            wtfile = os.path.join(data_folder, 'weather_data_' + date_bis)
            wtfile_sl = os.path.join(data_folder, 'weather_data_sl_' + date_bis)
            lat_n = int(lat_source) + 2
            lat_s = int(lat_source) - 2
            lon_w = int(lon_source) - 2
            lon_e = int(lon_source) + 2
            area = [lat_n, lon_w, lat_s, lon_e]
            # Retrieve files
            check_pl = era5_request_pressure(data_folder_era5, year_retday, month_retday, day_retday)
            check_sl = era5_request_single(data_folder_era5, year_retday, month_retday, day_retday)
            if check_pl == 0:
                with open('log_weather.txt', 'a+', encoding='utf-8', errors='surrogateescape') as logger_pl:
                    logger_pl.write(datetime.datetime.strftime(datetime.datetime.utcnow(), '%Y-%m-%d-%H:%M:%S') +
                                 ' Unable to download pressure level data for day ' + retrieved_day_s + '\n')
                return
            if check_sl == 0:
                with open('log_weather.txt', 'a+', encoding='utf-8', errors='surrogateescape') as logger_sl:
                    logger_sl.write(datetime.datetime.strftime(datetime.datetime.utcnow(), '%Y-%m-%d-%H:%M:%S') +
                                 ' Unable to download surface data for day ' + retrieved_day_s + '\n')
                return
            # Convert grib1 to grib2 with the NOAA Perl script. To make it more portable and avoiding the need to set up
            # many paths, I have included in the package also the required files and scripts that are originally
            # available in the grib2 installation folder
            print('Converting grib1 data to grib2')
            pl_grib_file = os.path.join(data_folder_era5, 'pressure_levels.grib ')
            sl_grib_file = os.path.join(data_folder_era5, 'surface.grib ')
            os_cmd = os.system('srun -n 1 grib_set -s edition=2 ' + pl_grib_file + wtfile)
            if os_cmd != 0:
                print('Command srun not found in the system')
                os.system('grib_set -s edition=2 ' + pl_grib_file + wtfile)
            os_cmd = os.system('srun -n 1 grib_set -s edition=2 ' + sl_grib_file + wtfile_sl)
            if os_cmd != 0:
                print('Command srun not found in the system')
                os.system('grib_set -s edition=2 ' + sl_grib_file + wtfile_sl)
            wtfile_prof = os.path.join(data_folder_era5, 'profile_' + date_bis + '.txt')
            wtfile_sl_location = os.path.join(data_folder_era5, 'data_location_' + date_bis + '.txt')
            print('Saving weather data along the vertical at the vent location')
            os_cmd = os.system('srun -n 1 wgrib2 ' + wtfile + ' -s -lon ' + slon_source + ' ' + slat_source + '  >'
                               + wtfile_prof)
            if os_cmd != 0:
                print('Command srun not found in the system')
                os.system('wgrib2 ' + wtfile + ' -s -lon ' + slon_source + ' ' + slat_source + '  >' + wtfile_prof)
            os_cmd = os.system('srun -n 1 wgrib2 ' + wtfile_sl + ' -s -lon ' + slon_source + ' ' + slat_source + '  >'
                               + wtfile_sl_location)
            if os_cmd != 0:
                print('Command srun not found in the system')
                os.system('wgrib2 ' + wtfile_sl + ' -s -lon ' + slon_source + ' ' + slat_source + '  >' +
                          wtfile_sl_location)
            # Split wtfile_prof into multiple file, each one for a specific time step
            splitlen = 148
            outputbase = os.path.join(data_folder_era5, 'profile_')
            input_prof = open(wtfile_prof, 'r', encoding='utf-8', errors='surrogateescape')
            count = 0
            dest = None
            steps = []
            for line_prof in input_prof:
                if count % splitlen == 0:
                    if dest:
                        dest.close()
                    first_line = line_prof.split(':')
                    val = first_line[2].split('d=')
                    dest = open(outputbase + val[1] + '.txt', 'w', encoding='utf-8', errors='surrogateescape',)
                    steps.append(val[1])
                dest.write(line_prof)
                count += 1
            input_prof.close()
            dest.close()
            # Split data_location into multiple file, each one for a specific time step
            splitlen = 5
            outputbase = os.path.join(data_folder_era5, 'data_location_')
            input_sl = open(wtfile_sl_location, 'r', encoding='utf-8', errors='surrogateescape')
            count = 0
            dest = None
            steps = []
            for line_sl in input_sl:
                if count % splitlen == 0:
                    if dest:
                        dest.close()
                    first_line = line_sl.split(':')
                    val = first_line[2].split('d=')
                    dest = open(outputbase + val[1] + '.txt', 'w', encoding='utf-8', errors='surrogateescape',)
                    steps.append(val[1])
                dest.write(line_sl)
                count += 1
            input_sl.close()
            dest.close()
        except BaseException:
            with open('log_weather.txt', 'a+', encoding='utf-8', errors='surrogateescape') as logger_era5:
                logger_era5.write(datetime.datetime.strftime(datetime.datetime.utcnow(), '%Y-%m-%d-%H:%M:%S') +
                             ' Unable to download weather data for day ' + retrieved_day_s + '\n')

    def gfs_retrieve(lon_source, lat_source, nfcst, time_in):
        import urllib.request
        import urllib.error
        from datetime import datetime, timedelta
        import shutil
        import time

        def wtfile_download(url_to_download, wtfile_to_download):
            print('Downloading forecast file ' + url)
            try:
                urllib.request.urlretrieve(url_to_download, wtfile_to_download)
            except (urllib.error.HTTPError, urllib.error.URLError):
                try:
                    time.sleep(60)
                    urllib.request.urlretrieve(url_to_download, wtfile_to_download)
                except (urllib.error.HTTPError, urllib.error.URLError):
                    try:
                        time.sleep(60)
                        urllib.request.urlretrieve(url_to_download, wtfile_to_download)
                    except (urllib.error.HTTPError, urllib.error.URLError):
                        print('Unable to retrieve URL ' + url_to_download)
                        sys.exit()

        def interpolate(slon, slat, corner_lon, corner_lat, zoom_to_location, wtfile_in, wtfile_interpolated,
                        wtfile_profile):
            from shutil import copyfile
            if zoom_to_location:
                os_cmd = os.system('srun -n 1 wgrib2 ' + wtfile_in + ' -set_grib_type same -new_grid_winds earth '
                                   '-new_grid latlon ' +
                                   corner_lon + ':400:0.01 ' + corner_lat + ':400:0.01 ' + wtfile_interpolated)
                if os_cmd != 0:
                    print('Command srun not found in the system')
                    os.system('wgrib2 ' + wtfile_in + ' -set_grib_type same -new_grid_winds earth -new_grid latlon ' +
                          corner_lon + ':400:0.01 ' + corner_lat + ':400:0.01 ' + wtfile_interpolated)
            else:
                copyfile(wtfile_in, wtfile_interpolated)
            print('Saving weather data along the vertical at the vent location')
            os_cmd = os.system('srun -n 1 wgrib2 ' + wtfile_in + ' -s -lon ' + slon + ' ' + slat + ' >' +
                               wtfile_profile)
            if os_cmd != 0:
                print('Command srun not found in the system')
                os.system('wgrib2 ' + wtfile_interpolated + ' -s -lon ' + slon + ' ' + slat + ' >' + wtfile_profile)

        slon_source_left = str(lon_source - 2)
        slon_source_right = str(lon_source + 2)
        slat_source_bottom = str(lat_source - 2)
        slat_source_top = str(lat_source + 2)
        if lon_source < 0:
            lon_source = 360 + lon_source
        slon_source = str(lon_source)
        slat_source = str(lat_source)
        lon_corner = str(int(lon_source - 2))
        lat_corner = str(int(lat_source - 2))
        urls = []
        wtfiles = []
        wtfiles_int = []
        wtfiles_prof = []
        zooms = []
        lon_corners = []
        lat_corners = []
        slon_sources = []
        slat_sources = []
        if time_in != 999:
            now = time_in
            now_str = str(time_in)
        else:
            now = datetime.utcnow()
            now_str = str(datetime.utcnow())
        day_before = str(time_in - timedelta(1))
        year_now = now_str[0:4]
        month_now = now_str[5:7]
        day_now = now_str[8:10]
        hour = now_str[11:13]
        year_yst = day_before[0:4]
        month_yst = day_before[5:7]
        day_yst = day_before[8:10]
        data_folder_anl = os.path.join(simulations, year_now + month_now + day_now)
        # Find last GFS analysis
        ihour = int(hour)
        if 0 <= ihour < 6:
            ianl = 0
        elif 6 <= ihour < 12:
            ianl = 6
        elif 12 <= ihour < 18:
            ianl = 12
        else:
            ianl = 18
        anl = '{:02d}'.format(ianl)
        year_anl = year_now
        month_anl = month_now
        day_anl = day_now
        url = ('https://nomads.ncep.noaa.gov/pub/data/nccf/com/gfs/prod/gfs.' + year_anl + month_anl + day_anl + '/' +
               anl)
        while True:
            try:
                urllib.request.urlopen(url)
                break
            except urllib.error.HTTPError:
                ianl = ianl - 6
                print('Analysis file at ' + anl + 'z not yet available. Retrieving the latest available')
            except urllib.error.URLError:
                ianl = ianl - 6
                print('Analysis file at ' + anl + 'z not yet available. Retrieving the latest available')
            if ianl < 0:  # this is in case the analysis at 00z is not available; in this case, ianl = -6 from above,
                # hence must be corrected. Additionally, the variable ianl will be updated later otherwise it would
                # affect ifcst
                anl = '18'
                ianl = 18
                year_anl = year_yst
                month_anl = month_yst
                day_anl = day_yst
                now -= timedelta(1)
                day_before = str(now - timedelta(1))
                year_yst = day_before[0:4]
                month_yst = day_before[5:7]
                day_yst = day_before[8:10]
            elif 0 <= ianl < 10:
                anl = '0' + str(ianl)
            else:
                anl = str(ianl)
            url = ('https://nomads.ncep.noaa.gov/pub/data/nccf/com/gfs/prod/gfs.' + year_anl + month_anl + day_anl + '/'
                   + anl)
        print('Most up to date GFS analysis: ' + url)

        # Retrieve weather data that best matches current time
        time_anl = datetime.strptime(year_anl + month_anl + day_anl + anl, '%Y%m%d%H')
        ifcst = int((time_in - time_anl).total_seconds() / 3600)
        if ianl < 0:
            ianl = 18
            ifcst = ihour + 6
        # Check all forecast files are available
        max_ifcst = ifcst + nfcst
        time_profile = time_in
        while ifcst < max_ifcst:
            fcst = 'f' + '{:03d}'.format(ifcst)
            wtfile_dwnl = 'gfs.t' + anl + 'z.pgrb2.0p25.' + fcst
            url = ('https://nomads.ncep.noaa.gov/pub/data/nccf/com/gfs/prod/gfs.' + year_anl + month_anl + day_anl + '/'
                   + anl + '/atmos/' + wtfile_dwnl)
            try:
                urllib.request.urlopen(url)
            except urllib.error.HTTPError:
                if ianl == 18:
                    break
                else:
                    ianl = ianl - 6
                    ifcst = ifcst + 6
                    print('Forecast file ' + wtfile_dwnl + ' not yet available. Retrieving the equivalent from the '
                          'previous forecast')
                    urls = []
                    wtfiles = []
                    max_ifcst = ifcst + nfcst
            except urllib.error.URLError:
                if ianl == 18:
                    break
                else:
                    ianl = ianl - 6
                    ifcst = ifcst + 6
                    print('Forecast file ' + wtfile_dwnl + ' not yet available. Retrieving the equivalent from the '
                          'previous forecast')
                    urls = []
                    wtfiles = []
                    max_ifcst = ifcst + nfcst
            if ianl < 0:
                ianl = 18
                year_anl = year_yst
                month_anl = month_yst
                day_anl = day_yst
                anl = str(ianl)
            elif 0 <= ianl < 10:
                anl = '0' + str(ianl)
            else:
                anl = str(ianl)
            fcst = 'f' + '{:03d}'.format(ifcst)
            wtfile_dwnl = 'gfs.t' + anl + 'z.pgrb2.0p25.' + fcst
            year_profile = str(time_profile)[0:4]
            month_profile = str(time_profile)[5:7]
            day_profile = str(time_profile)[8:10]
            hour_profile = str(time_profile)[11:13]
            abs_validity = year_profile + month_profile + day_profile + hour_profile
            wtfile_int = os.path.join(data_folder_anl, 'weather_data_interpolated_' + year_anl + month_anl + day_anl +
                                      anl + '_' + fcst,)
            wtfile = os.path.join(data_folder_anl, 'weather_data_' + year_anl + month_anl + day_anl + anl + '_' + fcst,)
            wtfile_prof = os.path.join(data_folder_anl, 'profile_' + abs_validity + '.txt')
            try:
                url = ('https://nomads.ncep.noaa.gov/cgi-bin/filter_gfs_0p25_1hr.pl?dir=%2Fgfs.' + year_anl + month_anl
                       + day_anl + '%2F' + anl + '%2Fatmos&file=' + wtfile_dwnl
                       + '&var_HGT=on&var_TMP=on&var_UGRD=on&var_VGRD=on&var_PRES=on&all_lev=on&subregion=&toplat='
                       + slat_source_top + '&leftlon=' + slon_source_left + '&rightlon=' + slon_source_right
                       + '&bottomlat=' + slat_source_bottom)
                urllib.request.urlopen(url)
                zoom = False
            except (urllib.error.HTTPError, urllib.error.URLError):
                time.sleep(60)
                try:
                    url = ('https://nomads.ncep.noaa.gov/cgi-bin/filter_gfs_0p25_1hr.pl?dir=%2Fgfs.' + year_anl
                           + month_anl + day_anl + '%2F' + anl + '%2Fatmos&file=' + wtfile_dwnl
                           + '&var_HGT=on&var_TMP=on&var_UGRD=on&var_VGRD=on&var_PRES=on&all_lev=on&subregion=&toplat='
                           + slat_source_top + '&leftlon=' + slon_source_left + '&rightlon=' + slon_source_right
                           + '&bottomlat=' + slat_source_bottom)
                    urllib.request.urlopen(url)
                    zoom = False
                except (urllib.error.HTTPError, urllib.error.URLError):
                    url = ('https://nomads.ncep.noaa.gov/pub/data/nccf/com/gfs/prod/gfs' + year_anl + month_anl +
                           day_anl + '/' + anl + '/atmos/' + wtfile_dwnl)
                    urllib.request.urlopen(url)
                    zoom = True
            urls.append(url)
            ifcst += 1
            wtfiles.append(wtfile)
            wtfiles_prof.append(wtfile_prof)
            wtfiles_int.append(wtfile_int)
            zooms.append(zoom)
            lon_corners.append(lon_corner)
            lat_corners.append(lat_corner)
            slon_sources.append(slon_source)
            slat_sources.append(slat_source)
            time_profile += timedelta(hours=1)
        n_downloaded_days = 0
        pools_dwnl = []
        n_pool_dwnl = 0
        while n_downloaded_days <= nfcst:
            end_day = n_downloaded_days + 24
            if end_day > nfcst:
                end_day = nfcst
            n_downloaded_days = end_day
            pools_dwnl.append(n_pool_dwnl)
            n_pool_dwnl += 1
            if n_downloaded_days == nfcst:
                break
        n_downloaded_days = 0
        n_pool_dwnl = 0
        while n_downloaded_days <= nfcst:
            start_day = n_downloaded_days
            end_day = n_downloaded_days + 24
            if end_day > nfcst:
                end_day = nfcst
            try:
                pools_dwnl[n_pool_dwnl] = ThreadingPool(24)
                pools_dwnl[n_pool_dwnl].map(wtfile_download, urls[start_day:end_day], wtfiles[start_day:end_day])
            except BaseException:
                print('Unable to doanload weather data')
                sys.exit()
            n_downloaded_days = end_day
            n_pool_dwnl += 1
            if n_downloaded_days == nfcst:
                break
        try:
            pool_dwnl = ThreadingPool(nfcst)
            pool_dwnl.map(
                interpolate,
                slon_sources,
                slat_sources,
                lon_corners,
                lat_corners,
                zooms,
                wtfiles,
                wtfiles_int,
                wtfiles_prof,
            )
        except BaseException:
            print('Error in weather data interpolation')
        if nfcst > 24:
            simulation_day_current = time_in
            simulation_day = simulation_day_current
            for i_file in range(0, len(wtfiles)):
                simulation_day_s = str(simulation_day)
                year_simday = simulation_day_s[0:4]
                month_simday = simulation_day_s[5:7]
                day_simday = simulation_day_s[8:10]
                data_folder_new = os.path.join(simulations, year_simday + month_simday + day_simday)
                try:
                    os.mkdir(data_folder_new)
                except FileExistsError:
                    print('Folder ' + data_folder_new + ' already exists')
                try:
                    shutil.move(wtfiles[i_file], data_folder_new)
                except shutil.Error:
                    print('File ' + wtfiles[i_file] + ' already present in ' + data_folder_new)
                try:
                    shutil.move(wtfiles_int[i_file], data_folder_new)
                except shutil.Error:
                    print('File ' + wtfiles_int[i_file] + ' already present in ' + data_folder_new)
                try:
                    shutil.move(wtfiles_prof[i_file], data_folder_new)
                except shutil.Error:
                    print('File ' + wtfiles_prof[i_file] + ' already present in ' + data_folder_new)
                simulation_day += timedelta(hours=1)

    def prepare_diagno_files(data_folder_diagno, year_diagno, month_diagno, day_diagno):
        """Prepare preupr.dat, presfc.dat and diagno.inp from the ERA5 or GFS data at the vent location. Returns the
        hourly T2m, surface temperature and surface pressure, or empty lists if the data cannot be processed"""

        def extract_grib_profile(wtfile_profile):
            """Vertical profile on the pressure levels above the vent: list of (height above the vent [m], u [m/s],
            v [m/s], T [K]) sorted by height. The variables are matched by pressure level"""
            levels = {}
            with open(wtfile_profile, 'r', encoding='utf-8', errors='surrogateescape') as file_profile:
                for line_profile in file_profile:
                    fields = line_profile.split(':')
                    if len(fields) < 5 or 'val=' not in line_profile:
                        continue
                    if 'mb' not in fields[4] or ' mb ' in fields[4]:
                        continue
                    value = float(line_profile.split('val=')[1])
                    level = levels.setdefault(fields[4], {})
                    if fields[3] == 'UGRD':
                        level['u'] = value
                    elif fields[3] == 'VGRD':
                        level['v'] = value
                    elif fields[3] == 'GP':
                        level['hgt'] = value / 9.8066
                    elif fields[3] == 'HGT':
                        level['hgt'] = value
                    elif fields[3] == 'TMP':
                        level['t'] = value
            profile_out = sorted((level['hgt'] - elevation, level['u'], level['v'], level['t'])
                                 for level in levels.values()
                                 if all(key in level for key in ('hgt', 'u', 'v', 't')) and level['hgt'] > elevation)
            if not profile_out:
                raise ValueError('No pressure level above the vent in ' + wtfile_profile)
            return profile_out

        def extract_grib_surface(wtfile_sl):
            """10 m wind components, 2 m temperature, surface (ERA5: soil level 1) temperature and surface pressure"""
            u_sl = None
            v_sl = None
            t2m_sl = None
            pz0_sl = None
            tz0_sl = None
            with open(wtfile_sl, 'r', encoding='utf-8', errors='surrogateescape') as file_sl:
                lines_sl = [line_sl for line_sl in file_sl if 'val=' in line_sl and len(line_sl.split(':')) > 4]
            for line_sl in lines_sl:
                fields = line_sl.split(':')
                value = float(line_sl.split('val=')[1])
                if mode == 'reanalysis' or mode == 'inversion':
                    if fields[3] == 'UGRD':
                        u_sl = value
                    elif fields[3] == 'VGRD':
                        v_sl = value
                    elif fields[3] == 'TMP':
                        t2m_sl = value
                    elif fields[3] == 'PRES':
                        pz0_sl = value
                    else:
                        tz0_sl = value
                else:
                    if fields[3] == 'UGRD' and fields[4] == '10 m above ground':
                        u_sl = value
                    elif fields[3] == 'VGRD' and fields[4] == '10 m above ground':
                        v_sl = value
                    elif fields[3] == 'TMP' and fields[4] == '2 m above ground':
                        t2m_sl = value
                    elif fields[3] == 'PRES' and fields[4] == 'surface':
                        pz0_sl = value
                    elif fields[3] == 'TMP' and fields[4] == 'surface':
                        tz0_sl = value
            if u_sl is None or v_sl is None or t2m_sl is None or pz0_sl is None or tz0_sl is None:
                raise ValueError('Unable to read all necessary meteorological parameters from ' + wtfile_sl)
            return u_sl, v_sl, t2m_sl, tz0_sl, pz0_sl

        def gamma_from_profile(profile_in, t2m_in):
            """Temperature gradient (K/km) between 2 m and GAMMA_LAYER_TOP above the ground"""
            points = [(2.0, t2m_in)] + [(level[0], level[3]) for level in profile_in if level[0] > 2.0]
            if len(points) < 2:
                raise ValueError('No temperature above 2 m to calculate GAMMA')
            z_top, t_top = points[-1]
            for (z_low, t_low), (z_high, t_high) in zip(points[:-1], points[1:]):
                if z_low <= GAMMA_LAYER_TOP <= z_high:
                    z_top = GAMMA_LAYER_TOP
                    t_top = t_low + (t_high - t_low) * (GAMMA_LAYER_TOP - z_low) / (z_high - z_low)
                    break
            return limit_gamma((t_top - t2m_in) / ((z_top - 2.0) / 1000))

        def upper_levels(profile_in, u10_in, v10_in):
            """Levels of preupr.dat (height [m above the ground], direction [deg], speed [m/s]): the levels below and at
            NWP_SURFACE_WIND_HEIGHT from the 10 m wind, then the pressure levels, in increasing order of height"""
            speed10, direction10 = wind_speed_direction(u10_in, v10_in)
            levels_out = [(height, direction10, speed10 * power_law_factor(NWP_SURFACE_WIND_HEIGHT, height))
                          for height in NWP_LOW_LEVELS + [int(NWP_SURFACE_WIND_HEIGHT)]]
            for height, u_level, v_level, _ in profile_in:
                if int(round(height)) <= levels_out[-1][0]:
                    continue
                speed_level, direction_level = wind_speed_direction(u_level, v_level)
                if speed_level >= MAX_PREUPR_WIND_SPEED or len(levels_out) - len(NWP_LOW_LEVELS) - 1 >= \
                        N_PRESSURE_LEVELS:
                    break
                levels_out.append((int(round(height)), direction_level, speed_level))
            return levels_out

        day_key = year_diagno + month_diagno + day_diagno
        retrieved_day_s = os.path.normpath(data_folder_diagno).split(os.sep)[-1]
        if wrf_on:
            raise NotImplementedError('WRF data are not supported yet')
        profile_files = {}
        surface_files = {}
        for file in os.listdir(data_folder_diagno):
            for pattern, files_dict in ((r'profile_(\d{10})\.txt', profile_files),
                                        (r'data_location_(\d{10})\.txt', surface_files)):
                match = re.fullmatch(pattern, file)
                if match and match.group(1).startswith(day_key):
                    files_dict[match.group(1)] = os.path.join(data_folder_diagno, file)
        if mode == 'reanalysis' or mode == 'inversion':
            surface_source = surface_files
        else:
            surface_source = profile_files  # The GFS files contain both the pressure levels and the surface data
        validities = [day_key + '{:02d}'.format(hour_v) for hour_v in range(24)]
        try:
            missing_hours = [validity[8:10] for validity in validities
                             if validity not in profile_files or validity not in surface_source]
            if missing_hours:
                raise ValueError('missing weather data for the hours ' + ', '.join(missing_hours) + ' UTC')
            tref_vector = []
            tsoil_vector = []
            press_vector = []
            gamma_values = []
            um_values = []
            vm_values = []
            surface_directions = []
            surface_speeds = []
            hourly_levels = []
            sfc_factor = surface_wind_factor(NWP_SURFACE_WIND_HEIGHT)
            for validity in validities:
                profile = extract_grib_profile(profile_files[validity])
                u10, v10, t2m, tz0, pz0 = extract_grib_surface(surface_source[validity])
                tref_vector.append(t2m)
                tsoil_vector.append(tz0)
                press_vector.append(pz0)
                gamma_values.append(gamma_from_profile(profile, t2m))
                um_values.append(u10 * sfc_factor)
                vm_values.append(v10 * sfc_factor)
                speed_sfc, direction_sfc = wind_speed_direction(u10 * sfc_factor, v10 * sfc_factor)
                surface_directions.append(direction_sfc)
                surface_speeds.append(speed_sfc)
                hourly_levels.append(upper_levels(profile, u10, v10))
            # Same number of levels in all hours, as required by preupr
            n_levels = min(len(levels) for levels in hourly_levels)
            if n_levels <= len(NWP_LOW_LEVELS) + 1:
                raise ValueError('no pressure level available above ' + str(NWP_SURFACE_WIND_HEIGHT) + ' m above the '
                                 'vent')
            tinf = sum(0.5 * (t_ref + t_soil) for t_ref, t_soil in zip(tref_vector, tsoil_vector)) / 24
            date_record = '{:2}'.format(year_diagno[2:4]) + '{:>2}'.format(str(int(month_diagno))) + \
                '{:>2}'.format(str(int(day_diagno)))
            with open(os.path.join(data_folder_diagno, 'preupr.dat'), 'w', encoding='utf-8',
                      errors='surrogateescape') as diagno_preupr:
                diagno_preupr.write('1          NSTA\n')
                diagno_preupr.write(str(n_levels) + '         LEVELS\n')
                diagno_preupr.write('0          NSTRHR\n')
                diagno_preupr.write('23         NENDHR\n')
                diagno_preupr.write('0.5          TDIF\n')
                diagno_preupr.write(str(len(DIAGNO_CELLZB) - 1) + '          NCELL\n')
                diagno_preupr.write(' '.join('{:g}.'.format(height) for height in DIAGNO_CELLZB) + '  CELLZB\n')
                diagno_preupr.write(year_diagno[2:4] + '       KYEAR\n')
                diagno_preupr.write(str(int(month_diagno)) + '       KMONTH\n')
                diagno_preupr.write(str(int(day_diagno)) + '       KDAY\n')
                diagno_preupr.write('2          IOPT\n')
                # The heights of the levels are already above the ground (vent), hence the elevation of the station is
                # 0: preupr subtracts it from the heights
                diagno_preupr.write('ST01' + ' ' + '{0:7.1f}'.format(easting / 1000) +
                                    '{0:7.1f}'.format(northing / 1000) + '{0:7.1f}'.format(0.0) + '\n')
                for validity, levels in zip(validities, hourly_levels):
                    levels = levels[:n_levels]
                    header = date_record + 'ST01' + ' ' + validity[8:10] + '00' + ' '
                    diagno_preupr.write(header + 'MET' + ''.join('{:>5}'.format(level[0]) for level in levels) +
                                        '\n')
                    diagno_preupr.write(header + 'DEG' + ''.join('{:>5}'.format(int(round(level[1])) % 360)
                                                                  for level in levels) + '\n')
                    diagno_preupr.write(header + 'MPS' + ''.join('{:>5}'.format(int(round(level[2] * 10)))
                                                                  for level in levels) + '\n')
            with open(os.path.join(data_folder_diagno, 'presfc.dat'), 'w', encoding='utf-8',
                      errors='surrogateescape') as diagno_presfc:
                diagno_presfc.write('1        NSTA\n')
                diagno_presfc.write('0        NSTRHR\n')
                diagno_presfc.write('23       NENDHR\n')
                diagno_presfc.write('0.5      TDIF\n')
                diagno_presfc.write(year_diagno[2:4] + '       KYEAR\n')
                diagno_presfc.write(str(int(month_diagno)) + '       KMONTH\n')
                diagno_presfc.write(str(int(day_diagno)) + '       KDAY\n')
                diagno_presfc.write('ST02' + '  ' + '{0:7.1f}'.format(easting / 1000) +
                                    '{0:7.1f}'.format(northing / 1000) + '\n')
                diagno_presfc.write(date_record + '  ST02' + '  WD' + '  DEG  ' +
                                    presfc_values(surface_directions, surface_speeds)[0] + '\n')
                diagno_presfc.write(date_record + '  ST02' + '  WS' + '  MPS  ' +
                                    presfc_values(surface_directions, surface_speeds)[1] + '\n')
            update_diagno_input(os.path.join(data_folder_diagno, 'diagno.inp'), 2, 1,
                                diagno_zswind(NWP_SURFACE_WIND_HEIGHT), gamma_values, tinf, um_values, vm_values)
        except Exception as error:
            print('Unable to prepare the DIAGNO input files for day ' + retrieved_day_s + ': ' + repr(error))
            write_weather_log('Unable to prepare DIAGNO input file for day ' + retrieved_day_s + ': ' + repr(error))
            return [], [], []
        for file in os.listdir(data_folder_diagno):
            if file.startswith('data_') or file.startswith('profile_') or file.startswith('weather_') or \
                    file.endswith('.grb'):
                os.remove(os.path.join(data_folder_diagno, file))
        return tref_vector, tsoil_vector, press_vector

    def presfc_values(directions_in, speeds_in):
        """Records of the 24 hourly wind directions (deg) and speeds (m/s) of presfc.dat; None is a missing value. The
        speeds above the limit of presfc (20 m/s) are written as missing"""
        direction_string = ''
        speed_string = ''
        for direction_in, speed_in in zip(directions_in, speeds_in):
            if direction_in is None or speed_in is None or speed_in < 0 or int(round(speed_in * 10)) > 200:
                direction_string += ' -1'
                speed_string += ' -1'
            else:
                direction_string += '{:>3}'.format(int(round(direction_in)) % 360)
                speed_string += '{:>3}'.format(int(round(speed_in * 10)))
        return direction_string, speed_string

    def extract_station_data(station_data_files_in, eastings_in, northings_in, zst_in, zwind_in, data_folder_in,
                             time_in):
        """Prepare presfc.dat and diagno.inp from the weather stations. eastings_in and northings_in are in km, zst_in
        and zwind_in are the heights (m above the ground) of the temperature sensor and of the anemometer. Returns the
        hourly air temperature, soil temperature and pressure averaged over the stations, or empty lists"""
        import math

        def read_value(fields_in, index):
            try:
                value = float(fields_in[index])
            except (ValueError, IndexError):
                return None
            return None if math.isnan(value) else value

        try:
            topography = read_topography(os.path.join(root, 'topography.grd'))
        except (OSError, ValueError, IndexError) as error:
            print('Unable to read topography.grd for the elevation of the weather stations: ' + repr(error))
            topography = None
        stations = []
        for i_st, station_file in enumerate(station_data_files_in):
            station = {'speed': [None] * 24, 'direction': [None] * 24, 'tref': [None] * 24, 'tsoil': [None] * 24,
                       'press': [None] * 24, 'easting': eastings_in[i_st], 'northing': northings_in[i_st],
                       'zst': zst_in[i_st], 'file': station_file, 'elevation': None}
            if topography is not None:
                station['elevation'] = topography_elevation(topography, eastings_in[i_st] * 1000,
                                                            northings_in[i_st] * 1000)
            hours_read = set()
            with open(station_file, encoding='utf-8-sig', errors='surrogateescape') as file:
                lines_wst = file.readlines()[1:]  # Skip header line
            for line_wst in lines_wst:
                fields = line_wst.strip().split(',')
                try:
                    record_time = datetime.datetime.strptime(fields[0][0:11], '%Y%m%d-%H')
                except ValueError:
                    continue
                if record_time.date() != time_in.date() or record_time.hour in hours_read:
                    continue  # Only the first record of each hour of the day is used
                hour_wst = record_time.hour
                hours_read.add(hour_wst)
                wind_speed = read_value(fields, 3)
                wind_direction = read_value(fields, 2)
                if wind_speed is not None and wind_direction is not None and wind_speed >= 0:
                    # Wind speed from km/h to m/s, brought to the height of the first DIAGNO cell
                    station['speed'][hour_wst] = wind_speed / 3.6 * surface_wind_factor(zwind_in[i_st])
                    station['direction'][hour_wst] = wind_direction % 360
                t_air = read_value(fields, 1)
                t_soil = read_value(fields, 5)
                pressure = read_value(fields, 4)
                if t_air is not None:
                    station['tref'][hour_wst] = t_air + 273.15
                    # When Tsoil is not available it is set equal to the air temperature
                    station['tsoil'][hour_wst] = t_soil + 273.15 if t_soil is not None else t_air + 273.15
                if pressure is not None:
                    station['press'][hour_wst] = pressure * 100
            if all(speed is None for speed in station['speed']):
                print('No valid wind data available for the specified time interval in ' + station_file)
                continue
            stations.append(station)
        if not stations:
            write_weather_log('No valid weather station data for day ' + str(time_in))
            return [], [], []
        n_valid_stations = len(stations)
        gamma_values = []
        um_values = []
        vm_values = []
        tref_vector = []
        tsoil_vector = []
        press_vector = []
        tinf_values = []
        gamma_methods = set()
        for hour_wst in range(24):
            winds = [wind_components(station['speed'][hour_wst], station['direction'][hour_wst])
                     for station in stations if station['speed'][hour_wst] is not None]
            if winds:
                um_values.append(sum(wind[0] for wind in winds) / len(winds))
                vm_values.append(sum(wind[1] for wind in winds) / len(winds))
            else:
                print('WARNING. No valid wind data at ' + '{:02d}'.format(hour_wst) + ':00 of day ' + str(time_in))
                um_values.append(0.0)
                vm_values.append(0.0)
            with_t = [station for station in stations if station['tref'][hour_wst] is not None]
            with_elevation = [station for station in with_t if station['elevation'] is not None]
            station_heights = [station['elevation'] + station['zst'] for station in with_elevation]
            if len(with_elevation) >= 2 and max(station_heights) - min(station_heights) >= \
                    MIN_STATION_ELEVATION_RANGE:
                gamma_values.append(limit_gamma(lapse_rate(station_heights, [station['tref'][hour_wst]
                                                                             for station in with_elevation])))
                gamma_methods.add('regression of the air temperature against the elevation of the stations')
            else:
                gammas = [(station['tref'][hour_wst] - station['tsoil'][hour_wst]) / (station['zst'] / 1000)
                          for station in with_t if station['zst'] > 0]
                gamma_values.append(limit_gamma(sum(gammas) / len(gammas)) if gammas else 0.0)
                gamma_methods.add('air and soil temperatures')
            for station in with_t:
                tinf_values.append(0.5 * (station['tref'][hour_wst] + station['tsoil'][hour_wst]))
            tref_vector.append(sum(station['tref'][hour_wst] for station in with_t) / len(with_t) if with_t else None)
            tsoil_vector.append(sum(station['tsoil'][hour_wst] for station in with_t) / len(with_t) if with_t else
                                None)
            with_p = [station['press'][hour_wst] for station in stations if station['press'][hour_wst] is not None]
            press_vector.append(sum(with_p) / len(with_p) if with_p else None)
        print('GAMMA of day ' + str(time_in)[0:10] + ' calculated from the ' + ' and '.join(sorted(gamma_methods)))
        # Hours without valid data are filled with the daily average (or standard values if no data are available)
        for vector, default_value in ((tref_vector, 288.15), (tsoil_vector, 288.15), (press_vector, 101300.0)):
            valid_values = [value for value in vector if value is not None]
            if not valid_values:
                print('WARNING. No valid data for some surface variables of day ' + str(time_in) + ', using ' +
                      str(default_value))
            fill_value = sum(valid_values) / len(valid_values) if valid_values else default_value
            vector[:] = [fill_value if value is None else value for value in vector]
        tinf = sum(tinf_values) / len(tinf_values) if tinf_values else 288.15
        year_start = str(time_in)[0:4]
        month_start = str(int(str(time_in)[5:7]))
        day_start = str(int(str(time_in)[8:10]))
        with open(os.path.join(data_folder_in, 'presfc.dat'), 'w', encoding='utf-8', errors='surrogateescape') as \
                diagno_presfc:
            diagno_presfc.write(str(n_valid_stations) + '        NSTA\n')
            diagno_presfc.write('0        NSTRHR\n')
            diagno_presfc.write('23       NENDHR\n')
            diagno_presfc.write('0.5      TDIF\n')
            diagno_presfc.write(year_start[2:4] + '       KYEAR\n')
            diagno_presfc.write(month_start + '       KMONTH\n')
            diagno_presfc.write(day_start + '       KDAY\n')
            for n_station, station in enumerate(stations):
                diagno_presfc.write('ST' + '{:02d}'.format(n_station + 1) + '  ' +
                                    '{0:7.1f}'.format(station['easting']) + '{0:7.1f}'.format(station['northing']) +
                                    '\n')
            for n_station, station in enumerate(stations):
                station_id = '  ST' + '{:02d}'.format(n_station + 1)
                direction_string, speed_string = presfc_values(station['direction'], station['speed'])
                date_record = '{:2}'.format(year_start[2:4]) + '{:>2}'.format(month_start) + '{:>2}'.format(day_start)
                diagno_presfc.write(date_record + station_id + '  WD' + '  DEG  ' + direction_string + '\n')
                diagno_presfc.write(date_record + station_id + '  WS' + '  MPS  ' + speed_string + '\n')
        try:
            update_diagno_input(os.path.join(data_folder_in, 'diagno.inp'), n_valid_stations, 0,
                                diagno_zswind(sum(zwind_in) / len(zwind_in)), gamma_values, tinf, um_values,
                                vm_values)
        except (OSError, ValueError) as error:
            print('Unable to process diagno.inp: ' + repr(error))
            write_weather_log('Unable to process diagno.inp for day ' + str(time_in) + ': ' + repr(error))
            return [], [], []
        return tref_vector, tsoil_vector, press_vector

    def save_surface_data(tref_surf, tsoil_surf, press_surf, data_folder_surf):
        with open(os.path.join(data_folder_surf, 'surface_data.txt'), 'w', encoding='UTF-8') as surface_data:
            surface_data.write('Time [HHMM] Tref[K]  Tz0[K]   P[Pa]\n')
            for i_surf in range(0, len(tref_surf)):
                surface_data.write('{:02d}'.format(i_surf) + '00' + '\t' + str(tref_surf[i_surf]) + '\t' +
                                   str(tsoil_surf[i_surf]) + '\t' + str(press_surf[i_surf]) + '\n')

    tref = None
    tsoil = None
    press = None
    analysis_start_s = str(analysis_start_in)
    year = analysis_start_s[0:4]
    month = analysis_start_s[5:7]
    day = analysis_start_s[8:10]
    data_folder = os.path.join(root, 'simulations', year + month + day)
    try:
        os.mkdir(data_folder)
    except FileExistsError:
        print('Folder ' + data_folder + ' already exists')
    # diagno.inp of the working folder is only a template (title and barriers): weather.py and run_models.py write
    # all the other entries. Without it, the default title is used
    try:
        copy('diagno.inp', os.path.join(data_folder, 'diagno.inp'))
    except FileNotFoundError:
        print('File diagno.inp not found, using the default template')
    if mode == 'forecast' and not wrf_on:
        if analysis_start_in == time_start:
            print('Retrieving GFS data for day ' + str(analysis_start_in)[0:10])
            gfs_retrieve(volc_lon, volc_lat, ((time_stop - time_start).days + 1) * 24, analysis_start_in)
    if era5_on:
        print('Retrieving ERA5 data for day ' + str(analysis_start_in)[0:10])
        era5_retrieve(volc_lon, volc_lat, analysis_start_in)
    if mode == 'forecast' or era5_on or wrf_on:
        tref, tsoil, press = prepare_diagno_files(data_folder, year, month, day)
    if weather_station_on:
        stations_input = open('weather_stations_list.csv', 'r', encoding='utf-8-sig', errors='surrogateescape',)
        print('Analysing weather station data for day ' + str(analysis_start_in)[0:10])
        records = []
        for line in stations_input:
            records.append(line.split('\n')[0])
        n_weather_stations = int(records[0])
        i = 1
        eastings = []
        northings = []
        station_data_files = []
        zst = []
        zwind = []
        while i <= n_weather_stations:
            station_fields = [field.strip() for field in records[i].split(',')]
            i += 1
            station_data_file = station_fields[3]
            if not os.path.isfile(os.path.join(root, 'weather_stations', station_data_file)):
                print('Weather station file ' + station_data_file + ' not found')
                continue
            out_utm = utm.from_latlon(float(station_fields[0]), float(station_fields[1]))
            eastings.append(out_utm[0] / 1000)
            northings.append(out_utm[1] / 1000)
            zst.append(float(station_fields[2]))
            # Optional fifth field: height of the anemometer above the ground. If missing, it is the same as the height
            # of the temperature sensor
            if len(station_fields) > 4 and station_fields[4] != '':
                zwind.append(float(station_fields[4]))
            else:
                zwind.append(float(station_fields[2]))
            station_data_files.append(os.path.join(root, 'weather_stations', station_data_file))
        tref, tsoil, press = extract_station_data(station_data_files, eastings, northings, zst, zwind, data_folder,
                                                  analysis_start_in)
    if not tref or not tsoil or not press:
        # Not sys.exit(): this runs in a thread of the pool and would stop the processing of all the days. The day
        # is processed again later, as surface_data.txt is not written
        print('Unable to save surface data because some data is missing')
        write_weather_log('Unable to save surface data for day ' + str(analysis_start_in) +
                          ' because some data is missing')
        return
    save_surface_data(tref, tsoil, press, data_folder)
    if not os.path.exists(os.path.join(data_folder, 'upper.dat')):
        with open(os.path.join(data_folder, 'upper.dat'), 'w', encoding='utf-8') as fake_upper:  # To not let DIAGNO
            # crash when using just presfc
            fake_upper.write('Fake upper.dat file')
        fake_upper.close()


def process_day(day_to_process):
    """Process the weather data of a day. Any error is logged and not raised: an exception (or sys.exit()) in a
    thread of the pool would stop the processing of all the other days"""
    try:
        automatic_weather(day_to_process)
    except BaseException as error:
        print('Unable to process weather data for day ' + str(day_to_process) + ': ' + repr(error))
        write_weather_log('Unable to process weather data for day ' + str(day_to_process) + ': ' + repr(error))


def day_completed(day_to_check, n_expected_files):
    """True if the weather data of the day have been processed, i.e. its folder contains the expected files and
    surface_data.txt contains the data"""
    folder_to_check = os.path.join(simulations, datetime.datetime.strftime(day_to_check, '%Y%m%d'))
    try:
        if len(os.listdir(folder_to_check)) < n_expected_files:
            return False
        with open(os.path.join(folder_to_check, 'surface_data.txt'), 'r', encoding='utf-8') as surface_file:
            return len(surface_file.readlines()) > 1
    except OSError:
        return False


def process_days(days_to_process):
    """Process the days in groups of max_number_processes simultaneous threads"""
    for start in range(0, len(days_to_process), max_number_processes):
        pool = ThreadingPool(max_number_processes)
        pool.map(process_day, days_to_process[start:start + max_number_processes])


root = os.getcwd()
simulations = os.path.join(root, 'simulations')
(
    mode,
    run_type,
    continuous_simulation,
    nsamples,
    time_start,
    time_stop,
    analysis_start,
    analysis_stop,
    era5_on,
    wrf_on,
    weather_station_on,
    elevation,
    volc_lat,
    volc_lon,
    easting,
    northing,
    max_number_processes,
    twodee_on,
    disgas_on,
    sampled_years,
    sampled_months,
    sampled_days,
) = read_arguments()


if not disgas_on and not twodee_on:
    print('Both DISGAS and TWODEE are turned off')
    sys.exit()

delta = time_stop - time_start
days_list = []
sampled_periods_end = []
# Generate a list of days in the time interval defined above
sampled_years_int = [int(i) for i in sampled_years]
sampled_months_int = [float(i) for i in sampled_months]
sampled_days_int = [float(i) for i in sampled_days]
for i in range(delta.days + 1):
    day_datetime = time_start + datetime.timedelta(days=i)
    if day_datetime.year in sampled_years_int or len(sampled_years_int) == 0:
        if day_datetime.month in sampled_months_int or len(sampled_months_int) == 0:
            if day_datetime.day in sampled_days_int or len(sampled_days_int) == 0:
                days_list.append(day_datetime)
# Create a new list of nsamples randomly-sampled periods
try:
    sampled_period_days = sample(days_list, nsamples)
except ValueError:
    print('ERROR. The sample is larger than the population of days')
    sys.exit()
try:
    os.mkdir(simulations)
except FileExistsError:
    print('Folder ' + simulations + ' already exists')
    if run_type == 'new':
        for filename in os.listdir(simulations):
            file_path = os.path.join(simulations, filename)
            rmtree(file_path)
if os.path.exists('log_weather.txt'):
    os.remove('log_weather.txt')
if os.path.exists('days_list.txt'):
    os.remove('days_list.txt')
logger = open('log_weather.txt', 'w', encoding='utf-8', errors='surrogateescape')
logger.write(datetime.datetime.strftime(datetime.datetime.utcnow(), '%Y-%m-%d-%H:%M:%S') +
             ' Unable to complete weather data processing for the following days\n')
# Create a text file with the list of sampled days
days_list_file = open('days_list.txt', 'a+', encoding='utf-8', errors='surrogateescape')
for i in range(nsamples):
    days_list_file.write(str(sampled_period_days[i]) + '\n')
days_list_file.close()
if mode == 'forecast' and continuous_simulation:
    for sampled_day in sorted(sampled_period_days):
        process_day(sampled_day)
else:
    process_days(sampled_period_days)
    if (mode == 'reanalysis' or mode == 'inversion') and weather_station_on and not era5_on:
        n_expected_weather_files = 4
    else:
        n_expected_weather_files = 5
    attempt = 1
    while True:
        # The days are checked from the list of the sampled days and not from the folders in simulations, so that also
        # the days whose folder has not been created are processed again
        days_to_reelaborate = [sampled_day for sampled_day in sampled_period_days
                               if not day_completed(sampled_day, n_expected_weather_files)]
        if len(days_to_reelaborate) == 0:
            write_weather_log('There are no days to re-elaborate')
            break
        if attempt >= 10:
            write_weather_log('Unable to complete the weather data processing of the following days after ' +
                              str(attempt) + ' attempts')
            for day_to_reelaborate in days_to_reelaborate:
                with open('log_weather.txt', 'a', encoding='utf-8', errors='surrogateescape') as log_file:
                    log_file.write(datetime.datetime.strftime(day_to_reelaborate, '%Y-%m-%d %H:%M:%S') + '\n')
            print('WARNING. Unable to complete the weather data processing of ' + str(len(days_to_reelaborate)) +
                  ' days out of ' + str(nsamples) + '. See log_weather.txt')
            break
        write_weather_log('Re-elaboratoring the following days')
        with open('log_weather.txt', 'a', encoding='utf-8', errors='surrogateescape') as log_file:
            for day_to_reelaborate in days_to_reelaborate:
                log_file.write(datetime.datetime.strftime(day_to_reelaborate, '%Y-%m-%d %H:%M:%S') + '\n')
        print('Re-elaborating ' + str(len(days_to_reelaborate)) + ' days in ' + str(REELABORATION_WAIT_SECONDS *
                                                                                   attempt) + ' s')
        time.sleep(REELABORATION_WAIT_SECONDS * attempt)
        process_days(days_to_reelaborate)
        attempt += 1
