import os
import numpy as np  # Asegurarse de importar numpy, ya que se usa en el código
from datetime import datetime, timedelta

# Importar los módulos propios (asegúrate de que estas rutas o el paquete estén correctamente configurados)
from atmosphere_artdeco import atmosphere_artdeco
from main_kdis_disort_artdeco import main_kdis_disort_artdeco
from surface_artdeco import surface_artdeco
from geometrics_artdeco import geometrics_artdeco
from prop_rad_cirrus_artdeco import prop_rad_cirrus_artdeco
from prop_rad_aer_artdeco import prop_rad_aer_artdeco
from particles_artdeco import particles_artdeco

# Definición de variables
path = r'C:\Users\ferna\Desktop\ARTDECO - FERNANDO'
min_wvl = 0.350
max_wvl = 0.408
v_date = datetime(2025, 2, 3, 12, 0, 0)
bool_cld = True
bool_aer = True
bool_sw = True
bool_lw = False
lat_place = 41.38
lon_place = 2.11

# Ejecución de funciones

# La función main_kdis_disort_artdeco funciona correctamente
main_kdis_disort_artdeco(path, min_wvl, max_wvl, v_date, bool_cld, bool_aer, bool_sw, bool_lw)

# atmosphere_artdeco "necesita retoques"; 
# te recomiendo revisar la implementación de ese módulo, 
# ya que puede requerir ajustes en los parámetros o en la forma de ejecución.
atmosphere_artdeco(path, v_date, bool_cld, bool_aer, bool_sw, bool_lw, lat_place, lon_place)

# La función surface_artdeco funciona correctamente
surface_artdeco(path, min_wvl, max_wvl, v_date, bool_cld, bool_aer, bool_sw, bool_lw, lat_place, lon_place)

# Se ejecuta la función geometrics_artdeco
geometrics_artdeco(path, v_date, bool_cld, bool_aer, bool_sw, bool_lw, lat_place, lon_place)

# Ejemplo de variables para la nube:
# v_cbh y v_cth representan las alturas base y tope del cirrus [km]
v_cbh = [1.0]   # Ejemplo: 1 km
v_cth = [2.0]   # Ejemplo: 2 km
k = 0  # Índice de la escena (en este ejemplo, el primero)

# v_h_lidar: perfil vertical de alturas (ejemplo de 0 a 20 km con 100 puntos)
y_nrb = np.linspace(0, 20, 100)
# t_par_z: perfil de temperatura en la nube (por ejemplo, de 250K a 270K)
t_par_z = [np.linspace(250, 270, 100)]
# a_par_z: perfil de coeficientes de extinción (por ejemplo, de 0.01 a 0.05 m^-1)
a_par_z = [np.linspace(0.01, 0.05, 100)]

# Inicialización de las variables de salida de prop_rad_cirrus_artdeco
m_ext_cld, m_asy_cld, m_ssa_cld, m_sc_cld, m_abs_cld, v_iwc_cld = (None,)*6

if bool_cld:
    m_ext_cld, m_asy_cld, m_ssa_cld, m_sc_cld, m_abs_cld, v_iwc_cld = prop_rad_cirrus_artdeco(
        path,
        (v_cbh[k], v_cth[k]),      # prop_geo: (cbh, cth)
        y_nrb,                     # Perfil de alturas del MPL
        t_par_z[0] + 273.15,       # Temperatura en Kelvin (se suma 273.15 para conversión, si es necesario)
        a_par_z[0] * 1e-3          # Extinción en m^-1 (multiplicada por 1e-3)
    )
if bool_aer:
    # Llamada a la función de aerosoles
    data_aeronet_prof, data_aeronet_interpn = prop_rad_aer_artdeco(path, v_date)

# Construcción de la "cell array" de propiedades de la nube
# (en MATLAB: prop_cld{1,1} = prop_geo; prop_cld{1,2} = m_ext_cld; etc.)
prop_cld = [None]*4
prop_cld[0] = m_ext_cld
prop_cld[1] = m_asy_cld
prop_cld[2] = m_ssa_cld
prop_cld[3] = m_sc_cld

# Construcción de la "cell array" de aerosoles
# (en MATLAB: prop_aer{1,1} = data_aeronet_prof; prop_aer{1,2} = data_aeronet_interpn)
prop_aer = [None]*2
prop_aer[0] = data_aeronet_prof
prop_aer[1] = data_aeronet_interpn

particles_artdeco(path,v_date, bool_cld, bool_aer, bool_sw, bool_lw, prop_cld, prop_aer)