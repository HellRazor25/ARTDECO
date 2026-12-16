##############################################################################
##                                                                          ##
## Additional configuration file used to define specific parameters         ##
## for the definition of particles and clouds in ARTDECO.                   ##
##                                                                          ##
##############################################################################

## Definition of particles parameterization.
## Pattern:
## [particle name, use_betal flag, interp. flag, H-G flag, 
##  integrated opacity at 550 nm, vertical distribution type,
##  parameters for the vertical distribution (0, 1 or 2 parameters)]
##
## particle name : 
Particle_option = [
   ["aerosol_lw", False, True, True, 8.38484406e-02, "layer", 0.000],
   ["aerosol_lw", False, True, True, 1.98226786e-02, "layer", 1.000],
   ["aerosol_lw", False, True, True, 1.25981264e-03, "layer", 2.000],
   ["2025011612_1_cld_lw", False, True, True, 2.00795009e-02, "layer", 8.000],
   ["2025011612_2_cld_lw", False, True, True, 2.00723048e-02, "layer", 9.000],
            ]

































## Truncation method for the phase matrix. Possibilities :
##     - "none"
##     - "potter"
##     - "dfit"
##     - "dm"
Truncation_method = "dm"

## Number of expansion coefficients.
## If Number_of_betal = -1 or Number_of_betal = "optimized", ARTDECO will 
## automatically set it to the optimized value regarding the number of 
## quadrature points (so called number of streams) for the radiative transfer.
Number_of_betal = 16

## Should the intensity correction (TMS) of Nakajima & Tanaka (1988)
## should be applied ?
## If so, the Number_of_betal should be set to "optimized".
TMS_correction = False


###########################################################################
##                                                                       ##
## Advanced parameters for the Potter truncation method.                 ##
##  (Only used if Truncation_method = "potter")                          ##
##                                                                       ##
###########################################################################

## Theta_min (default = 14.0)
Theta_min = 14.0

## Theta_max (default = 15.0)
Theta_max = 15.0


###########################################################################
##                                                                       ##
## Advanced parameters for the d-fit truncation method.                  ##
##  (Only used if Truncation_method = "dfit")                            ##
##                                                                       ##
###########################################################################

## Theta_cut (default = 0.0)
Theta_cut = 0.0

## Fit all (default = False) ?
Fit_all = False


###########################################################################
##                                                                       ##
## No user changes should be necessary under this line.                  ##
##                                                                       ##
###########################################################################

def AdvancedParameters():
    return Theta_min, Theta_max

##############################################################################
##                                                                          ##
## No user changes should be necessary under this line.                     ##
##                                                                          ##
##############################################################################
def BasicParameters():
    if Number_of_betal == "optimized":
        Nbl = -1
    else:
        Nbl = Number_of_betal
    
    return Particle_option, Truncation_method, Nbl, TMS_correction

def PotterParameters():
    return Theta_min, Theta_max

def DfitParameters():
    return Theta_cut, Fit_all
 

# Procedencia y supuestos del diagnóstico local (UTC):
# {
#   "mplnet_validation": {
#     "mode": "explicit_local_file",
#     "file": "/mnt/c/Users/ferna/Desktop/Alex/ARTDECO_SEPTEMBER/ARTDECO/validation/20261009/data/MPLNET_V3_L1_AER_20250116_MPL44263_Barcelona.nc4"
#   },
#   "aerosol": {
#     "aeronet_file": "/mnt/c/Users/ferna/Desktop/Alex/ARTDECO_SEPTEMBER/ARTDECO/validation/20261009/data/AERONET_20250115_20250117_ALM15.all",
#     "aeronet_site": "Barcelona",
#     "aeronet_inversion_level": "ALM15",
#     "aeronet_local_read_errors": [],
#     "aeronet_measured_utc": "2025-01-17T09:25:44",
#     "target_utc": "2025-01-16T12:00:00",
#     "age_days": 0.8928703703703704,
#     "historical_replay": false,
#     "aod_columns": [
#       "AOD_Extinction-Total[440nm]",
#       "AOD_Extinction-Total[675nm]",
#       "AOD_Extinction-Total[870nm]",
#       "AOD_Extinction-Total[1020nm]"
#     ],
#     "spectral_edge_policy": "nearest",
#     "sw_scattering_required": false,
#     "ssa_g_extrapolated_um": [],
#     "surface_albedo_440_675_870_1020": [
#       0.06282,
#       0.12087,
#       0.23253,
#       0.23897
#     ],
#     "mplnet_file": "/mnt/c/Users/ferna/Desktop/Alex/ARTDECO_SEPTEMBER/ARTDECO/validation/20261009/data/MPLNET_V3_L1_AER_20250116_MPL44263_Barcelona.nc4",
#     "mplnet_center_utc": "2025-01-16T11:59:30.000000",
#     "mplnet_age_days": 0.00034722222222222224,
#     "mplnet_variable": "extinction",
#     "mplnet_historical_replay": false,
#     "profile_policy": "MPLNET-positive-extinction-weights normalized to AERONET-AOD550",
#     "near_surface_policy": "hold first positive observed bin below minimum lidar height",
#     "vertical_domain_agl_km": [
#       0.005,
#       20.0
#     ],
#     "aod550": 0.10493093185923429
#   },
#   "aerosol_profile": {
#     "shape": [
#       31,
#       3
#     ],
#     "aod550_sum": 0.10493093185923429,
#     "spectrum_shape": null
#   },
#   "surface": {
#     "policy": "existing_NOAA20_selection_or_current_LW_defaults",
#     "created": {
#       "lw_surface_py": "/mnt/c/Users/ferna/Desktop/Alex/ARTDECO_SEPTEMBER/ARTDECO/APP/INPUTS/GAC/LW/LW_2025011612/config/surface.py"
#     }
#   },
#   "atmosphere": {
#     "source": "/mnt/c/Users/ferna/Desktop/Alex/ARTDECO_SEPTEMBER/ARTDECO/APP/ARTDECO-1.2.0/lib/atm/reference/atm_afgl_us62.dat",
#     "kind": "standard",
#     "reason": "Diagnóstico explícito: atmósfera estándar existente, sin descargar radiosondeo",
#     "atmospheric_profile": "afgl_us62",
#     "in_ppmv": false
#   },
#   "cloud": {
#     "kind": "AFGL_temperature_synthetic_ice_cloud",
#     "base_km": 8.0,
#     "top_km": 10.0,
#     "temperature_source": "/mnt/c/Users/ferna/Desktop/Alex/ARTDECO_SEPTEMBER/ARTDECO/APP/ARTDECO-1.2.0/lib/atm/reference/atm_afgl_us62.dat",
#     "extinction_policy": "uniform_2e-5_m_inverse",
#     "sample_height_km": [
#       0.0,
#       0.20202020202020202,
#       0.40404040404040403,
#       0.6060606060606061,
#       0.8080808080808081,
#       1.0101010101010102,
#       1.2121212121212122,
#       1.4141414141414141,
#       1.6161616161616161,
#       1.8181818181818181,
#       2.0202020202020203,
#       2.2222222222222223,
#       2.4242424242424243,
#       2.6262626262626263,
#       2.8282828282828283,
#       3.0303030303030303,
#       3.2323232323232323,
#       3.4343434343434343,
#       3.6363636363636362,
#       3.8383838383838382,
#       4.040404040404041,
#       4.242424242424242,
#       4.444444444444445,
#       4.646464646464646,
#       4.848484848484849,
#       5.05050505050505,
#       5.252525252525253,
#       5.454545454545454,
#       5.656565656565657,
#       5.858585858585858,
#       6.0606060606060606,
#       6.262626262626262,
#       6.4646464646464645,
#       6.666666666666667,
#       6.8686868686868685,
#       7.070707070707071,
#       7.2727272727272725,
#       7.474747474747475,
#       7.6767676767676765,
#       7.878787878787879,
#       8.080808080808081,
#       8.282828282828282,
#       8.484848484848484,
#       8.686868686868687,
#       8.88888888888889,
#       9.09090909090909,
#       9.292929292929292,
#       9.494949494949495,
#       9.696969696969697,
#       9.8989898989899,
#       10.1010101010101,
#       10.303030303030303,
#       10.505050505050505,
#       10.707070707070708,
#       10.909090909090908,
#       11.11111111111111,
#       11.313131313131313,
#       11.515151515151516,
#       11.717171717171716,
#       11.919191919191919,
#       12.121212121212121,
#       12.323232323232324,
#       12.525252525252524,
#       12.727272727272727,
#       12.929292929292929,
#       13.131313131313131,
#       13.333333333333334,
#       13.535353535353535,
#       13.737373737373737,
#       13.93939393939394,
#       14.141414141414142,
#       14.343434343434343,
#       14.545454545454545,
#       14.747474747474747,
#       14.94949494949495,
#       15.15151515151515,
#       15.353535353535353,
#       15.555555555555555,
#       15.757575757575758,
#       15.959595959595958,
#       16.161616161616163,
#       16.363636363636363,
#       16.565656565656564,
#       16.767676767676768,
#       16.96969696969697,
#       17.171717171717173,
#       17.373737373737374,
#       17.575757575757574,
#       17.77777777777778,
#       17.97979797979798,
#       18.18181818181818,
#       18.383838383838384,
#       18.585858585858585,
#       18.78787878787879,
#       18.98989898989899,
#       19.19191919191919,
#       19.393939393939394,
#       19.595959595959595,
#       19.7979797979798,
#       20.0
#     ],
#     "sample_temperature_K": [
#       288.2,
#       286.8868686868687,
#       285.57373737373734,
#       284.26060606060605,
#       282.94747474747476,
#       281.6343434343434,
#       280.3212121212121,
#       279.0080808080808,
#       277.69494949494947,
#       276.3818181818182,
#       275.0686868686869,
#       273.75555555555553,
#       272.44242424242424,
#       271.12929292929294,
#       269.8161616161616,
#       268.5030303030303,
#       267.189898989899,
#       265.87676767676766,
#       264.56363636363636,
#       263.250505050505,
#       261.9373737373737,
#       260.6242424242424,
#       259.3111111111111,
#       257.9979797979798,
#       256.6848484848485,
#       255.37171717171717,
#       254.05858585858584,
#       252.74545454545455,
#       251.43232323232323,
#       250.1191919191919,
#       248.80606060606058,
#       247.4929292929293,
#       246.17979797979797,
#       244.86666666666665,
#       243.55353535353535,
#       242.24040404040403,
#       240.9272727272727,
#       239.61414141414141,
#       238.3010101010101,
#       236.98787878787877,
#       235.67474747474745,
#       234.36161616161615,
#       233.04848484848483,
#       231.7353535353535,
#       230.42222222222222,
#       229.11818181818182,
#       227.82525252525252,
#       226.53232323232322,
#       225.23939393939395,
#       223.94646464646465,
#       222.64343434343436,
#       221.33030303030304,
#       220.01717171717172,
#       218.7040404040404,
#       217.3909090909091,
#       216.7888888888889,
#       216.76868686868687,
#       216.74848484848485,
#       216.72828282828283,
#       216.7080808080808,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7,
#       216.7
#     ],
#     "sample_extinction_m_inverse": [
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05,
#       2e-05
#     ]
#   }
# }
