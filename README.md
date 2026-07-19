# EFEL (Elastic Fault, Earthquake, and Landslide) Model for Landlab 

Set of components for use in Landlab for generating faults of variable geometry and simulating surface deformation resultant from interseismic creep and coseismic deformation using elastic dislocations with a model for coseismic landslides. 

## Components
There are four primary components within EFEL.

### DippingFault
Component for generating faults with a constant fault length and strike, but with a variable number of "panels" with different dips and widths. Component also can be used to generate surface deformation from interseismic creep on portions of the fault that are designated to be creeping.

### VerticalFault
Component for generating faults with a constant vertical dip and fault width, but with a variable number of "panels" with different strikes and lengths. Component also can be used to generate surface deformation from interseismic creep on portions of the fault that are designated to be creeping.

### EarthquakeSequence
Component for generating earthquake catalogs and also for simulating surface deformation for resultant from individual earthquakes.

### CoseismicLandslider
Component for calculating location of expected coseismic landslides resultant from earthquakes. Component will also fail and route material expected to fail during an earthquake.

## Dependencies
All of the components are designed to work with Landlab(https://github.com/landlab/landlab) and requires a functioning installation of Landlab that is on the path within the environment being used to run any models using these components. 

Additionally, the DippingFault, VerticalFault, and EarthquakeSequence component makes use of the okada4py (https://github.com/jolivetr/okada4py) repository and requires a compiled and functional version of okada4py that is on the path within the environment being used to run any models using these components.

## Tutorials
There are four different Jupyter Notebooks that serve as tutorials for the components.
* Tutorial I provides a background on elastic dislocations and some usage of the okada4py codes that the components use to solve for surface deformation
* Tutorial II introduces the DippingFault and VerticalFault components
* Tutorial III introduces the EarthquakeSequence component
* Tutorial IV introduces the CoseismicLandslider component


