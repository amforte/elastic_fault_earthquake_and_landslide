# EFEL (Elastic Fault, Earthquake, and Landslide) Model v1.0.1 for Landlab 
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25566082.svg)](https://doi.org/10.5281/zenodo.25566082)

Written by Adam M. Forte - Department of Geology & Geophysics, Louisiana State University

Set of components for use in Landlab for generating faults of variable geometry and simulating surface deformation resultant from interseismic creep and coseismic deformation using elastic dislocations with a model for coseismic landslides based on a Newmark rigid-sliding block model and estimation of peak ground acceleration. 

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
All of the components are designed to work with [Landlab](https://github.com/landlab/landlab) and require a functioning installation of Landlab that is on the path within the environment being used to run any models using these components. 

Additionally, the DippingFault, VerticalFault, and EarthquakeSequence components make use of the [okada4py](https://github.com/jolivetr/okada4py) repository and requires a compiled and functional version of okada4py that is on the path within the environment being used to run any models using these components.

None of the components have any dependencies that are not also dependencies for either Landlab or okada4py. The tutorials require the Jupyter and TQDM package.

## Tutorials
There are four different Jupyter Notebooks that serve as tutorials for the components.
* Tutorial I provides a background on elastic dislocations and some usage of the okada4py codes that the components use to solve for surface deformation
* Tutorial II introduces the DippingFault and VerticalFault components
* Tutorial III introduces the EarthquakeSequence component
* Tutorial IV introduces the CoseismicLandslider component

## Citations
If you're using any of these component in a publication, please at minimum cite the paper that documents the components, the repository for okada4py, and the relevant main citations for Landlab:

1. A.M. Forte, In Review, EFEL 1.0: An integrated set of components for Landlab to simulate landscape evolution from fault creep, earthquakes, and coseismic landslides. Geosci Model Dev

2. Romain Jolivet. (2024). jollivetr/okada4py: First release (1.0.0). Zenodo. https://doi.org/10.5281/zenodo.14170827

3. Hobley, D.E.J., Adams, J.M., Nudurupati, S.S., Hutton, E.W.H., Gasparini, N.M., Istanbulluoglu, E., Tucker, G.E., 2017, Creative computing with Landlab: an open-source toolkit for building, coupling, and exploring two-dimensional numerical models of Earth-surface dynamics. ESurf: 5(1): 21-46. https://doi.org/10.5194/esurf-5-21-2017

4. Barnhart, K.R., Hutton, E.W.H., Tucker, G.E., Gasparini, N.M., Istanbulluoglu, E., Hobley, D.E.J., Lyons, N.J., Mouchene, M., Nudurupati, S.S., Adams, J.M., Bandaragoda, C., 2020, Short communication: Landlab v2.0: a software package for Earth surface dynamics. ESurf: 8(2): 379-397. https://doi.org/10.5194/esurf-8-379-2020

If you're using the *CoseismicLandslider*, please also cite the paper for *BedrockLandslider*:

5. Campforts B., Shobe C.M., Steer P., Vanmaercke M., Lague D., Braun J., (2020) HyLands 1.0: a hybrid landscape evolution model to simulate the impact of landslides and landslide-derived sediment on landscape evolution. Geosci Model Dev: 13(9):3863–86. https://dx.doi.org/10.5194/esurf-6-1-2018

It also would be a good practice to cite the publications whose data or equations were adapted within the EFEL components:

6. Okada, Y. (1992), Internal deformation due to shear and tensile faults in a half-space, Bulletin of the Seismological Society of America, 82(2), 1018-1040

If using topographic correction in either fault components or *EarthquakeSequence*:

7. Langer, L., Ragon, T., Sladen, A., Tromp, J. (2020), Impact of topography on earthquake static slip estimates, Tectonophysics, 791, 228566

If using the default settings of the *EarthquakeSequence* component:

8. Kagan, Y.Y. (2002). Seismic moment distribution revisited: I. Statistical results, Geophyiscal Journal International, 148(3), 520-541
     
9. Kagan, Y.Y., Jackson, D.D. (2000). Probabilistic forecasting of earthquakes,Geophyiscal Journal International, 143(2), 438-453
     
10. Leonard, M. (2014). Self-Consistent Earthquake Fault-Scaling Relations: Update and Extension to Stable Continental Strike-Slip Faults, Bulletin of the Seismological Society of America, 104(6), 2953-2965

If using the 'WC94' rupture scaling relationships within the *EarthquakeSequence* component:

11. Wells, D.L., Coppersmith, K.J. (1994). New empirical relationships among magnitude, rupture length, rupture width, rupture area, and subsurface displacement, Bulletin of the Seismological Society of America, 84(4), 974-1002

If using the 'B10' rupture scaling relationships within the *EarthquakeSequence* component:

12. Blaser, L., Kruger, F., Ohrnberger, M., Scherbaum, F. (2010). Scaling relationships of Earthquake Source Parameter Estimates with Special Focus on Subduction Environment, Bulletin of the Seismological Society of America, 100(6), 2914-2926. https://doi.org/10.1785/0120100111

If using the aftershock model in *EarthquakeSequence*:

13. Turcotte, D.L., Holliday, J.R., Rundel, J.B. (2007). BASS, an alternative to ETAS, Geophysical Research Letters, 34(12), 2007GL029696

If using the *CoseismicLandslider*:

14. Jibson, R.W. (2007) Regression models for estimating coseismic landslide displacement. Engineering Geology: 91(2-4): 209-218. https://doi.org/10.1016/j.enggeo.2007.01.013
    
If using either the 'y12' or 'y14' V_s30 methods in the *CoseismicLandslider*:

15. Iwahashi, J., Pike, R.J. (2007) Automated classifications of topography from DEMs by an unsupervised nested-means algorithm and a three-part geometric signature. Geomorphology: 86(3-4): 409-444. https://doi.org/10.1016/j.geomorph.2006.09.012

If using the 'y12' V_s30 method in the *CoseismicLandslider*:

16. Yong, A., Hough, S.E., Iwahashi, J., Braverman, A. (2012) A Terrain-Based Site-Conditions Map of California with Implications for the Contiguous United States. Bulletin of the Seismological Society of America: 102(1):114-128. https://doi.org/10.1785/0120100262
    
If using the 'y14' V_s30 method in the *CoseismicLandslider*:

17. Yong, A. (2016) Comparison of Measured and Proxy-Based V_S30 Values inCalifornia. Earthquake Spectra: 32(1): 171-192. https://doi.org/10.1193/013114EQS025M
    
If using the 'aw09' V_s30 method in the *CoseismicLandslider*:

18. Allen, T.I., Wald, D.J. (2009) On the Use of High-Resolution Topographic Data as a Proxy for Seismic Site Conditions (VS30). Bulletin of the Seismological Society of America: 99(2A): 935-943. https://doi.org/10.1785/0120080255

If using the 'cy08' GMPE in the *CoseismicLandslider*:

19. Chiou, B.S.-J., Youngs, R.R. (2008) An NGA Model for the Average Horizontal Component of Peak Ground Motion and Response Spectra. Earthquake Spectra: 24(1): 173-215. https://doi.org/10.1193/1.2894832
   
If using the 'aea16' GMPE in the *CoseismicLandslider*:

20. Abrahamson, N., Gregor, N., Addo, K. (2016) BC Hydro Ground Motion Prediction Equations for Subduction Earthquakes. Earthquake Spectra: 32(1): 23-44. https://doi.org/10.1193/051712EQS188MR

If using the 'pea11' GMPE in the *CoseismicLandslider*:

21. Pezeshk, S., Zandieh, A., Tavakoli, B. (2011) Hybrid Empirical Ground-Motion Prediction Equations for Eastern North America Using NGA Models and Updated Seismological Parameters. Bulletin of the Seismological Society of America: 101(4): 1859-1870. https://doi.org/10.1785/0120100144
