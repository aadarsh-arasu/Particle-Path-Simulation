# Particle-Path-Simulation
This folder contains two python files and many binary files from the [pickle](https://docs.python.org/3/library/pickle.html) python library. The python files are responsible for creating and plotting the binary files whereas the binary files hold the information of an expeiment setup.
## ExperimentSetup.py
The first part of the code sets up the magnet array, and acts indipendently from the rest of the code that acts as the charged particle simulation part. The lines between the magnet initialization anf the initialization of the lists is what dictates the experiment setup. After that math below is performed and at the end position, velocity,  as a function of time is stored in a binary file with the provided "run_name".

$$
F=qv\times B;F=ma
$$ 
<p align="center">
set equal to each other and solve for acceleration
</p>

$$
a= \frac{qv\times B}{m}
$$
<p align="center">
integrate using runge kutta method for velocity
</p>

$$
v=\int a*dt
$$
<p align="center">
integrate using runge kutta method again for displacement
</p>

$$
r=\int v*dt
$$

## PlotPaths.py
This python file serves to read and plot the binary files made by *ExperminetSetup.py*. You can select the binary file to read by changing "run_name" to be the wanted file. The "box" variable can be changed to represent the 3d bounds of the desired plot. The plotting is done by a function which takes in two ints representing the positinal axes that needs to be plotted as well as a [matplotlib axes](https://matplotlib.org/stable/api/axes_api.html). The code after the function can be changed to create the needed plots.

## Workflow
ExperimentSetup.py, is to be run first, which generates a pickle file that the PlotPaths.py can then read to plot and interpret as needed.