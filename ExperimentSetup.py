import math

import numpy as np
import matplotlib.pyplot as plt
import magpylib as magpy
import pickle
import ChargedParticle
import random

# conversion constants
intom = 0.0254
gausstotesla = 10 ** -4

# calculates the magnitude a vector
def mag(vector):
    sum = 0
    for a in vector:
        sum += a ** 2
    return np.sqrt(sum)

# setting up in real life values
magnet_dimension = np.array([0.0613, 0.499, 1.002]) * intom #[x, y, z]
magnet_strength = 13.03 * 1000 * gausstotesla # gotten from SPTL github OWL-eye/Panel-Verification-Plots\MagnetStrengthCalculator.py

spacing = np.array([(4.0 * 10 ** -2) / intom + .125, 0.5935, 1.125]) * intom # spacing from center to center of magnet (x, y, z)
gridShape = (2, 9, 5) # (number of panels, rows, columns)
positions = []
# make a list of x y and z positions
for i in range(len(gridShape)):
    positions.append(
        np.linspace(-(gridShape[i] - 1) / 2 * spacing[i], (gridShape[i] - 1) / 2 * spacing[i], num=gridShape[i]))

magnet_array = []
magnet_panels = magpy.Collection()
# go from positions to a magnet array in magpylib
for x in positions[0]:
    for y in positions[1]:
        for z in positions[2]:
            temp = magnet_strength
            # if y < 0:
            #     temp = -temp
            magnet = magpy.magnet.Cuboid(polarization=(temp, 0, 0),
                                         dimension=(magnet_dimension[0], magnet_dimension[1], magnet_dimension[2]),
                                         position=(x, y, z))
            magnet_array.append(magnet)

magnet_panels.add(magnet_array)

# ____________________________ MAGNET SETUP ABOVE ____________________________

# number of steps to trace
steps = 10000 
run_name= "736setup"
# initial conditions to change
num_particles = 5
rng = np.random.default_rng()

# generate array of particles
particles = []
for i in range(num_particles):
    rand_angle = rng.uniform(low=-math.pi/200, high=math.pi/200, size=2)
    # generate random polar coordinates
    rand_rad = rng.uniform(low=0,high=0.0025)
    rand_theta = rng.uniform(low=0,high=2*math.pi)
    # convert to cartesian coordinates
    rand_x = rand_rad*np.cos(rand_theta)#rng.uniform(low=-.01, high=.01)
    rand_y = rand_rad*np.sin(rand_theta)#rng.uniform(low=-.01, high=.01)
    rand_energy = rng.uniform(low=0,high=10)

    source_position = np.array([rand_x, rand_y, -10.88*intom])
    particles.append(ChargedParticle.Electron(pos_init=source_position,
                                              energy=rand_energy,
                                              vel_unit_vector=[np.sin(rand_angle[0])*np.cos(rand_angle[1]),
                                                               np.sin(rand_angle[0])*np.sin(rand_angle[1]),
                                                               np.cos(rand_angle[0])])) 
    #See ChargedParticle.py to see the associated class

# initialize lists to save data to
KE_list = np.full((len(particles), steps), np.nan)
v_list = np.full((len(particles), steps, 3), np.nan)
B_list = np.full((len(particles), steps, 3), np.nan)
r_list = np.full((len(particles), steps, 3), np.nan)


for i in range(len(particles)):
    #modify the particle specific paramteres 

    dt = 0.001 / mag(particles[i].vel)
    run_i = 0

    q = particles[i].charge
    gamma = particles[i].gamma
    mass = particles[i].mass
    v_curr = particles[i].vel
    r_curr = particles[i].pos
    B_curr = magnet_panels.getB(r_curr)

    while run_i < steps:
        '''
        from F = qv x B and F=ma, we get a = (qv x B)/m
        then using the Runge-Kutta method two times we get an estimated value for the double integral ie. position
        '''
        k1v = (q / (gamma * mass)) * (np.cross(v_curr, B_curr))
        k2v = (q / (gamma * mass)) * (np.cross(v_curr + dt * k1v / 2., B_curr))
        k3v = (q / (gamma * mass)) * (np.cross(v_curr + dt * k2v / 2., B_curr))
        k4v = (q / (gamma * mass)) * (np.cross(v_curr + dt * k3v, B_curr))

        k1r = v_curr
        k2r = v_curr + k1v * dt / 2.
        k3r = v_curr + k2v * dt / 2.
        k4r = v_curr + k3v * dt

        v_curr = v_curr + (dt / 6.) * (k1v + 2. * k2v + 2. * k3v + k4v)
        r_curr = r_curr + (dt / 6.) * (k1r + 2. * k2r + 2. * k3r + k4r)

        # __________________________ Done with RK __________________________
        B_curr = magnet_panels.getB(r_curr)

        KE_curr = particles[i].calc_KE(v_curr)

        # update the lists with the data
        r_list[i, run_i] = r_curr
        v_list[i, run_i] = v_curr
        KE_list[i, run_i] = KE_curr
        B_list[i, run_i] = B_curr

        if mag(r_curr) > 2.5:
            print('Loop broken - Particle ' + str(i+1) + ' is too far from magnet')
            print(' -> Percent of KE conserved:', str(KE_curr/KE_list[i, 0] * 100))
            break
        else:
            run_i = run_i + 1

#save data to a file to be used by PlotPaths.py
pickle.dump([r_list, v_list, magnet_panels, B_list, particles], open(run_name + ".p", "wb"))