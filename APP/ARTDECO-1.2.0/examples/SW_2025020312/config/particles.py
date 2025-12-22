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
   ["2025020312_1_aer_sw", False, True, True, 0.00001, "layer",0.005],
   ["2025020312_2_aer_sw", False, True, True, 0.00001, "layer",0.010],
   ["2025020312_3_aer_sw", False, True, True, 0.00006, "layer",0.020],
   ["2025020312_4_aer_sw", False, True, True, 0.00006, "layer",0.030],
   ["2025020312_5_aer_sw", False, True, True, 0.00006, "layer",0.040],
   ["2025020312_6_aer_sw", False, True, True, 0.00006, "layer",0.050],
   ["2025020312_7_aer_sw", False, True, True, 0.00229, "layer",0.100],
   ["2025020312_8_aer_sw", False, True, True, 0.00483, "layer",0.200],
   ["2025020312_9_aer_sw", False, True, True, 0.00887, "layer",0.400],
   ["2025020312_10_aer_sw", False, True, True, 0.00691, "layer",0.600],
   ["2025020312_11_aer_sw", False, True, True, 0.00503, "layer",0.800],
   ["2025020312_12_aer_sw", False, True, True, 0.00461, "layer",1.000],
   ["2025020312_13_aer_sw", False, True, True, 0.01135, "layer",2.000],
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
 

