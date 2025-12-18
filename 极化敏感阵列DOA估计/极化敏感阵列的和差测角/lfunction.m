function y = lfunction(lamda,L,angle)
    y=lamda/pi/sin(pi*L/lamda)*(cos(pi*L/lamda*cos(angle))-cos(pi*L/lamda))/sin(angle);