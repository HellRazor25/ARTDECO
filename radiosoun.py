import requests
from requests.auth import HTTPBasicAuth
from datetime import datetime

def radiosoun():
    # Credenciales y URL base
    username = 'fernando.pincay'
    password = 'Mimadre196455!'
    base_url = 'https://drive.tsc.upc.edu/index.php/login'
    
    # Solicitar la fecha al usuario
    print("Ingrese la fecha del archivo que desea descargar (en formato YYYY-MM-DD):")
    date_input = input("Fecha: ")
    
    try:
        # Convertir la fecha ingresada
        date_obj = datetime.strptime(date_input, "%Y-%m-%d")
        year = date_obj.year
        
        # Determinar el formato del nombre del archivo
        if year < 2013:
            file_name = date_obj.strftime("%y%m%d")  # Formato yymmdd para años antes de 2013
        else:
            file_name = date_obj.strftime("%Y%m%d")  # Formato yyyymmdd para años desde 2013
        
        # Construir la ruta del archivo
        file_path = f'/Lidar/upclidar_Data/Radiosoundings/{year}/DORSBCNT0001_00{file_name}'
        download_url = f'{base_url}?dir={file_path}&fileid=85852156'
        
        # Descargar el archivo
        response = requests.get(download_url, auth=HTTPBasicAuth(username, password))
        if response.status_code == 200:
            with open(f'DORSBCNT0001_00{file_name}', 'wb') as file:
                file.write(response.content)
            print(f"Archivo {file_name} descargado exitosamente.")
        else:
            print(f"No se pudo descargar el archivo. Código de estado: {response.status_code}")
    except ValueError:
        print("Formato de fecha inválido. Por favor, use el formato YYYY-MM-DD.")