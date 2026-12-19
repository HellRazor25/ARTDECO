# Slim version of Python
FROM python:3.12


# Set working directory and copy app
WORKDIR /APP
COPY APP/ .
COPY scripts/ /scripts/
COPY requirements.txt .

# Download Package Information and install dependencies
RUN apt-get update -y && \
    apt-get install -y xauth && \
    apt-get install -y python3-tk tk libgfortran5 libgomp1 && \
    rm -rf /var/lib/apt/lists/* && \
    pip install --no-cache-dir -r requirements.txt

ARG UID=1000
ARG GID=1000

ENV USERNAME myNewUserName

RUN groupadd -g $GID $USERNAME && \
    useradd -m -u $UID -g $GID -s /bin/bash $USERNAME && \
    mkdir -p /APP/OUTPUTS /APP/INPUTS/resources/Radiosoundings && \
    touch /APP/dates_ARTDECO.txt && \
    chown $USERNAME:$USERNAME /APP/OUTPUTS /APP/dates_ARTDECO.txt /APP/INPUTS/resources /APP/INPUTS/resources/Radiosoundings && \
    chmod +x /APP/ARTDECO-1.2.0/src/artdeco
USER $USERNAME
CMD ["python3", "Main_inputs_ARTDECO.py"]
