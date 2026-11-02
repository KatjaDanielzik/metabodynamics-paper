# Before submitting
- check all figures are correct
- update renv: renv::update()
- clean figures and results folder -> code should be reproducible (+ src/data_processing.R)
- add primary data? (anonymize?, minimal dataset: only metabolite names for nucleotide metabolism)

# REAMDE
This repository contains the source code and data necessary to reproduce the results and figures of the publication 
What is in this repository?
  
  data:
  src: how to reproduce the cellmig analysis (cellmig_analysis.R) and simulation (simulate_cellmig.R)
fig: how to reproduce the individual figures in the manuscript

Any questions? Create an issue!


# Using renv package to provide reproducible enviroment
Project initialization: renv::init()
install packages: install.packages or renv::install()
update after installing packages run renv::update() to update enviroment

Upon transfer of projects renv will automatically bootstrap itself, 
downloading and installing the appropriate version of renv. 
It will also ask them if they want to download and install all the packages 
it needs by running renv::restore().

Update package versions with renv::update() and renv::snapshot() 

Go back to old versions (because dependencies might brake): renv::restore() 
to roll back changes to the project library and revert to the known good state 
recorded in your lockfile. If you need to roll back to an even older version, 
take a look at renv::history() and renv::revert().