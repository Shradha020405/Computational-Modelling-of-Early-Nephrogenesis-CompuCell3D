# Computational Modelling of Nephrogenesis Using CompuCell3D

## Project Overview

This project focuses on the computational modelling of early **nephrogenesis**, the developmental process through which functional nephrons are formed in the embryonic kidney. Using CompuCell3D (CC3D), an agent-based, cellular Potts model framework, this work explores cellular interactions and signalling-mediated regulation during kidney development.

The model aims to investigate how interactions between the ureteric tree and the surrounding cap mesenchyme, together with local signalling environments, contribute to the organisation and differentiation of nephron progenitor cells.

## Biological Background

Nephrogenesis is a highly coordinated developmental process involving reciprocal interactions between the ureteric tree and the cap mesenchyme.

The ureteric bud undergoes repeated branching while inducing surrounding mesenchymal cells to undergo condensation and differentiation. A specialised population of cap mesenchyme cells surrounds the tips of the ureteric tree and maintains the nephron progenitor compartment.

The maintenance, commitment, and differentiation of these progenitors are regulated by several signalling pathways, including WNT, BMP and associated niche signalling mechanisms.

Understanding these interactions is important for investigating the mechanisms underlying normal kidney development and abnormalities arising from disrupted nephrogenesis.

## Computational Approach

The model was developed using **CompuCell3D**, which implements the Cellular Potts Model (CPM) to simulate multicellular systems.

Cells are represented as spatially extended agents on a lattice, allowing the simulation of cellular organisation, interactions, migration and changes in cell populations.

The computational framework incorporates:

- Cellular interactions between different populations.
- Spatially regulated signalling molecule production and diffusion.
- Threshold-dependent signalling responses.
- Progenitor cell maintenance and differentiation.
- Dynamic changes in cell populations over simulation time.

## Cell Populations

The model incorporates distinct cellular populations involved in nephrogenesis, including:

- **Cap Mesenchyme (CM):** Represents the undifferentiated nephron progenitor population surrounding ureteric bud tips.
- **Ureteric Epithelium / Wall:** Represents the ureteric structure involved in reciprocal signalling with the surrounding mesenchyme.
- **Basement Membrane (BM):** Represents the boundary-associated structural component of the simulated tissue.
- **Nephron Progenitor Cells (npcells):** Represents the differentiated nephron progenitor population.
- **Stroma (Stroma):** Represents the Foxd1 stromal population

## Signalling Network

The model explores selected molecular signalling components associated with nephrogenesis.

| Signalling component | Modelled relevance |
|---|---|
| WNT9B | Ureteric bud-associated chemotactic signalling |
| WNT4 | Marker and regulator associated with nephron progenitor induction  |
| RSPO1 | WNT signalling potentiator that enhances the cells ability to respond to WNT signals |
| CITED1 | Marker associated with the undifferentiated cap mesenchyme cells |
| FGF8 | Marker and regulator associated with nephron progenitor induction |
| WNT1 | Associated with Nephron progenitor induction |

The computational framework uses molecular concentration thresholds and signalling-dependent rules to investigate how changes in the signalling environment can influence progenitor cell behaviour.

## Simulation and Analysis

The simulations were implemented using Python-based CompuCell3D configuration and scripting.

The model incorporates:

- Cellular Potts Model-based cell dynamics.
- Diffusion and decay of signalling fields.
- Spatially regulated secretion of signalling molecules.
- Threshold-based activation of signalling responses.
- Monitoring of cell populations and molecular field concentrations over Monte Carlo Steps (MCS).

Simulation outputs are analysed to investigate changes in cellular populations and signalling dynamics over time.


## Running the Simulation

1. Install CompuCell3D and its associated Python environment.
2. Clone or download this repository.
3. Open the simulation configuration file newsim_nephro.cc3d using CompuCell3D Player, if included in the repository.
4. Run the simulation using the CompuCell3D interface.


## Research Significance

Computational modelling provides a means to investigate complex developmental processes by studying how local cellular interactions and signalling mechanisms collectively influence tissue organisation.

This project explores the use of multicellular simulations to investigate nephrogenesis, with particular emphasis on nephron progenitor dynamics and signalling-mediated regulation.

The model provides a computational framework for examining hypotheses concerning the relationship between signalling networks, cellular behaviour and progenitor cell differentiation during kidney development.

## Acknowledgements

This work was undertaken as part of a minor research project at the Indian Institute of Science Education and Research (IISER) Thiruvananthapuram.

**Framework:** CompuCell3D

**Research Area:** Computational Developmental Biology | Systems Biology | Nephrogenesis

---

*This repository contains computational models and simulation code developed as part of an academic research project. The model represents a simplified computational framework and should not be interpreted as a complete representation of biological nephrogenesis.*
