import requests
import os

# Base URL para las descargas
           #https://mplnet.gsfc.nasa.gov/download?app=download_tool&version=V3&level=L1&product=AER&site=Barcelona&year=2025&month=01&day=01&eyear=2025&emonth=01&eday=04&no_qa=0&no_flags=0&var=aerosol_top
BASE_URL = "https://mplnet.gsfc.nasa.gov/download"

# Función para solicitar fechas al usuario
def obtener_fechas():
    while True:
        try:
            sdate = input("Introduce la fecha de inicio (YYYYMMDD): ").strip()
            edate = input("Introduce la fecha de fin (YYYYMMDD): ").strip()
            # Validar el formato de las fechas
            if len(sdate) != 8 or len(edate) != 8 or not sdate.isdigit() or not edate.isdigit():
                raise ValueError("Formato de fecha inválido. Usa el formato YYYYMMDD.")
            
            return sdate, edate
        except ValueError as e:
            print(e)


sdate, edate = obtener_fechas()
# Obtener fechas del usuario
year  = int(sdate[0:4])   # año  (YYYY)
month = int(sdate[4:6])   # mes  (MM)
day   = int(sdate[6:8]) 
eyear  = int(edate[0:4])   # año  (YYYY)
emonth = int(edate[4:6])   # mes  (MM)
eday   = int(edate[6:8])   # día  (DD)
# Parámetros para la solicitud
params = {
    "app": "download_tool", 
    "site": "Barcelona",
    "year": year, # Fecha de inicio proporcionada por el usuario
    "day": day,
    "month": month,
    "eyear": eyear, # Fecha de inicio proporcionada por el usuario
    "eday": eday,
    "emonth": emonth,
    "version": "V3",
    "level": "L1",
    "product": "AER",
    "no_qa": "false",     # Excluir variables de calidad (false = incluir)
    "no_flags": "false",  # Excluir flags (false = incluir)
    "var": "aerosol_top"  # Variable específica a descargar
}

# Directorio donde guardar los archivos
download_dir = "mplnet_downloads"
os.makedirs(download_dir, exist_ok=True)

# Realizar la solicitud GET
print(f"Realizando la solicitud...{BASE_URL}")
response = requests.get(BASE_URL, params=params)

if response.status_code == 200:
    # Extraer el nombre del archivo del encabezado Content-Disposition si está presente
    content_disposition = response.headers.get('Content-Disposition')
    if content_disposition:
        filename = content_disposition.split("filename=")[-1].strip('"')
    else:
        # Si no hay Content-Disposition, usar un nombre genérico
        filename = f"mplnet_data_{params['sdate']}_to_{params['edate']}.zip"

    file_path = os.path.join(download_dir, filename)

    # Guardar el contenido del archivo
    with open(file_path, 'wb') as file:
        file.write(response.content)
    print(f"Archivo descargado correctamente: {file_path}")
else:
    print(f"Error al descargar los datos. Código de estado: {response.status_code}")
