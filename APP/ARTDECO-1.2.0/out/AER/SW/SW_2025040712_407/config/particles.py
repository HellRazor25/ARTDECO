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
   ["2025040712_1_aer_sw", False, True, True, 0.00003, "layer",0.005],
   ["2025040712_2_aer_sw", False, True, True, 0.00003, "layer",0.010],
   ["2025040712_3_aer_sw", False, True, True, 0.00013, "layer",0.020],
   ["2025040712_4_aer_sw", False, True, True, 0.00013, "layer",0.030],
   ["2025040712_5_aer_sw", False, True, True, 0.00013, "layer",0.040],
   ["2025040712_6_aer_sw", False, True, True, 0.00013, "layer",0.050],
   ["2025040712_7_aer_sw", False, True, True, 0.00511, "layer",0.100],
   ["2025040712_8_aer_sw", False, True, True, 0.01050, "layer",0.200],
   ["2025040712_9_aer_sw", False, True, True, 0.02264, "layer",0.400],
   ["2025040712_10_aer_sw", False, True, True, 0.02595, "layer",0.600],
   ["2025040712_11_aer_sw", False, True, True, 0.01152, "layer",0.800],
   ["2025040712_12_aer_sw", False, True, True, 0.00649, "layer",1.000],
   ["2025040712_13_aer_sw", False, True, True, 0.03388, "layer",2.000],
   ["2025040712_14_aer_sw", False, True, True, 0.01453, "layer",3.000],
   ["2025040712_15_aer_sw", False, True, True, 0.00332, "layer",4.000],
   ["2025040712_16_aer_sw", False, True, True, 0.00173, "layer",5.000],
   ["2025040712_17_aer_sw", False, True, True, 0.00111, "layer",6.000],
   ["2025040712_18_aer_sw", False, True, True, 0.00035, "layer",7.000],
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
Number_of_betal = 10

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
 

