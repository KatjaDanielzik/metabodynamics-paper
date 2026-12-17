# REAMDE
This repository contains the source code and data necessary to reproduce the results and figures of the manuscript:
MetaboDynamics: A Bayesian Approach to Quantifying the Plasticity of Longitudinal Metabolite Abundances
https://doi.org/10.64898/2026.12.10.771662 
  
- data: primary data set and public data
- src: how to reproduce the analysis of the primary and public data set with MetaboDynamics
- Markdowns contain the code to reproduce the figures in the respective markdown name

Any questions? Create an issue!


# Using renv package to provide reproducible enviroment
To install the specific package versions needed for reproduction of analysis
install the renv package and call renv::restore(). That recreates the exact
enviroment used for analysis.
