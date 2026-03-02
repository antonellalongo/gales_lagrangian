#!/bin/bash
source ~/project/gales/tpl/setenv_gales
/usr/bin/mpirun -np 1 ./executable_lagr_pp 2> log.txt 
