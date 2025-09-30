import numpy as np

# constants
kev = 1.6e-19 * 1.0e3
c = 2.99e8

# Protons have different mass and charge from an electron
class Proton:
    def __init__(self, pos_init, energy, vel_unit_vector=[0, 0, 1]):
        # initializing properties of proton based on inputs
        self.mass = (1.672 * 10 ** -27)
        self.charge = (1.602176634 * 10 ** -19)

        self.energy = energy
        self.KE = energy * kev

        self.pos = pos_init

        self.gamma = 1. + (self.KE / (self.mass * c ** 2))
        self.mag_vel = c * np.sqrt(1. - self.gamma ** (-2.))
        self.vel = self.mag_vel * np.asarray(vel_unit_vector)

    # used for confirming conservation of energy
    def calc_KE(self, v_curr):
        self.KE = self.mass * c ** 2. * ((1. - (mag(v_curr) / c) ** 2.) ** (-0.5) - 1.)
        return self.KE

# Electrons have different mass and charge from a proton
class Electron:
    def __init__(self, pos_init, energy, vel_unit_vector=[0, 0, 1]):
        self.mass = (9.109 * 10 ** -31)
        self.charge = -1 * (1.602176634 * 10 ** -19)

        self.energy = energy
        self.KE = energy * kev

        self.pos = pos_init

        self.gamma = 1. + (self.KE / (self.mass * c ** 2))
        self.mag_vel = c * np.sqrt(1. - self.gamma ** (-2.))
        self.vel = self.mag_vel * np.asarray(vel_unit_vector)

    # used for confirming conservation of energy
    def calc_KE(self, v_curr):
        self.KE = self.mass * c ** 2. * ((1. - (mag(v_curr) / c) ** 2.) ** (-0.5) - 1.)
        return self.KE


# calculate the magnitude of a vector
def mag(vector):
    sum = 0
    for a in vector:
        sum += a ** 2
    return np.sqrt(sum)
