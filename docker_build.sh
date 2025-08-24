#!/bin/bash

sudo docker build --build-arg UID=$(id -u $USER) --build-arg GID=$(id -g $USER) -t app1 .
