##############################################################################
##                                                                          ##
## Additional configuration file used to define specific parameters         ##
## for the geometric configurations in ARTDECO.                             ##
##                                                                          ##
##############################################################################

################################
## Incident radiation.        ##
################################

## In kdis mode : name of the incident spectrum characterization.
## The program will then read the file "./lib/solrad/solrad_<name>.dat"
Incident_spectrum = "kurudz_medium"

## In monochromatic mode, is the beam source specified by the user ? 
## Otherwise its value will be set to 1.
Fbeam_user = False
## If True, which value ?
Fbeam_value = 3.141592653

################################
## Solar configuration.       ##
################################

## Solar configuration mode :
##      - "angle" : Solar zenith angles will be defined.
##      - "position" : lat-lon positions and time will be defined.
Solar_configuration_mode = "angle"

## if Solar_configuration_mode = "angle", list of solar 
## zenith angles (in degree).
Solar_zenith_angle_list = [34.508]

## if Solar_configuration_mode = "position", list of position-time
## with the format :
## Geographic_position = [
##             [longitude1, latitude1, day1 of the year, time1 (decimal, UT)],
##             [longitude2, latitude2, day2 of the year, time2 (decimal, UT)],
##             ...,
##             ]
Geographic_position = [
	]

################################
## Observation geometry.      ##
################################

## List of view zenith angles (in degree).
View_zenith_angle_list = [0.0]

## List of view azimuthal angles (in degree).
View_azimuthal_angle_list = [0.0, 90.0, 180.0,]
    

    ##########################################################################
    ##                                                                      ##
    ## No user changes should be necessary under this line.                 ##
    ##                                                                      ##
    ##########################################################################
def BasicParameters(mode):
    ## FBeam specification.
    FBeam = []
    if Fbeam_user:
        FBeam.append(Fbeam_value)
    
    Solar_configuration_list = []
    if Solar_configuration_mode == "angle":
        for i in range(len(Solar_zenith_angle_list)):
            Solar_configuration_list.append([Solar_zenith_angle_list[i]])
    elif Solar_configuration_mode == "position":
        for i in range(len(Geographic_position)):
                Solar_configuration_list.append(Geographic_position[i])
    
    return Incident_spectrum, FBeam, \
        Solar_configuration_mode, Solar_configuration_list, \
        View_zenith_angle_list, View_azimuthal_angle_list
                         

    

