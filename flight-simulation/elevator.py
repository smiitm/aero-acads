import numpy as np

def elevator_pulse(duration):
    # keeping elevator deflections to be 2 degree
    
    # for elevator defelection of 2 rad, extermes things are happening
    # like amplitude delta u is order of 1000, and delta theta about 100
    delta = np.deg2rad(2)

    def control(t):
        if 0 <= t <= duration:
            return delta
        else:
            return 0

    return control