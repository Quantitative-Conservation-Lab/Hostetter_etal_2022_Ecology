# [Modeling spatiotemporal abundance and movement dynamics using an integrated spatial capture-recapture movement model](https://doi.org/10.1002/ecy.3772)

### Hostetter, N. J., E. V. Regehr, R. R. Wilson, J. A. Royle, and S. J. Converse

### Ecology

### Code/Data DOI: [https://doi.org/10.5061/dryad.pk0p2ngq7](https://doi.org/10.5061/dryad.pk0p2ngq7)

### Please contact the first author for questions about the code or data: Nathan Hostetter (njhostet@ncsu.edu)
__________________________________________________________________________________________________________________________________________

## Abstract:
Animal movement is a fundamental ecological process affecting the survival and reproduction of individuals, the structure of populations, and the dynamics of communities. Methods to quantify animal movement and spatiotemporal abundances, however, are generally separate and thus omit linkages between individual-level and population-level processes. We describe an integrated spatial capture-recapture (SCR) movement model to jointly estimate (1) the number and distribution of individuals in a defined spatial region and (2) movement of those individuals through time. We applied our model to a study of polar bears (Ursus maritimus) in a 28,125 km2 survey area of the eastern Chukchi Sea, USA in 2015 that incorporated capture-recapture and telemetry data. In simulation studies, the model provided unbiased estimates of movement, abundance, and detection parameters using a bivariate normal random walk and correlated random walk movement process. Our case study provided detailed evidence of directional movement persistence for both male and female bears, where individuals regularly traversed areas larger than the survey area during the 36-day study period. Scaling from individual- to population-level inferences, we found that densities varied from < 0.75 bears/625 km2 grid cell/day in nearshore cells to 1.6–2.5 bears/grid cell/day for cells surrounded by sea ice. Daily abundance estimates ranged from 53–69 bears, with no trend across days. The cumulative number of unique bears that used the survey area increased through time due to movements into and out of the area, resulting in an estimated 171 individuals using the survey area during the study (95% credible interval 124–250). Abundance estimates were similar to a previous multi-year integrated population model using capture-recapture and telemetry data (2008–2016; Regehr et al. 2018). Overall, the SCR-movement model successfully quantified both individual- and population-level space use, including the effects of landscape characteristics on movement, abundance, and detection, while linking the movement and abundance processes to directly estimate density within a prescribed spatial region and temporal period. Integrated SCR-movement models provide a generalizable approach to incorporate greater movement realism into population dynamics and link movement to emergent properties including spatiotemporal densities and abundances.

## Code 
1. [R scripts](./R scripts/): This folder contains code to load data and run the simulation study (S1) and the case study (S2) presented in the manuscript. 

2. [Data](./Data/): This folder contains the data required for the simulation study (S1) and the case study (S2) presented in the manuscript


## Data
Datasets used in this project are all found in the [Data](./Data):

1) effortLines_raw_final_06july16       
Description: Survey effort shapefile required for simulation study. See manuscript for detailed description.

2) gridCells_final_06july16       
Description: Study area shapefile required for simulation study. See manuscript for detailed description. 

3) CaseStudyData.txt      
Description: Formatted data to run the case study analysis. See manuscript for details


