# RIS Based RF-PUF
## By Seth Kantz and Matthew Delafield

### Description
MATLAB simulations to develop a Physical Unclonable Function (PUF) that is based on a Reconfigurable Intelligent Surface (RIS).  Creates an equivalent circuit model with random variations in each.  Then creates a unique fingerprint across differing temps, forward currents, and frequencies.  The fingerprints then have noise added to them and are compared for uniqueness.  

### Usage
Tested on MATLAB R2024b.  Requires Simulink and Simscape Electrical.  You may need to add extra files to path in order to run as expected.  Open main.mlx and run all to execute the core behavior and generate the graphs.  If running with the default 100, expect to take a very long time.  See the source folder for the support functions developed for use.

analyze_generated_ris_data.m will require you to update the path to include the output of main.mlx.  Once pointed to that you can run and analyze the generated RIS simulation data, with RF fingerprints, and uniqueness and reliability compared with noise applied.

### Structure
- main.mlx - Main file for generating 100 unique cells
- analyze_generated_ris_data.m - noise and analysis of generated cells
- src/substrate_impedance.m - calculated temperature and freq dependent impedance for substrate
- src/R_on.m - calculates pin diode forward resistance based on temp and I_f
- RIS_ON.slx - on circuit / simscape file
- RIS_OFF.slx - off circuit / simscape file

- folders ris_runs and ris_slide_outputs contain graphs / outputted data

## references and disclosure

[1] C. Herder, M. -D. Yu, F. Koushanfar and S. Devadas, "Physical Unclonable Functions and Applications: A Tutorial," in Proceedings of the IEEE, vol. 102, no. 8, pp. 1126-1141, Aug. 2014, doi: 10.1109/JPROC.2014.2320516. https://ieeexplore.ieee.org/document/6823677 

[2] E. Stachura, N. Wellander, and E. Cherkaev, “Quantitative analysis of passive intermodulation and surface roughness,” Studies in Applied Mathematics, 2024, doi: https://doi.org/10.1111/sapm.12688  

[3] S. Kantz, M. Delafield.  Github Repo.  https://github.com/sethjkantz/EE6760_RF_PUF 

[4] E. Björnson, Ö. Özdogan, and E. G. Larsson, “Reconfigurable Intelligent Surfaces: Three Myths and Two Critical Questions,” June 05, 2020. doi: 10.1109/MCOM.001.2000407. 

[5] Björnson, E., Wymeersch, H., Matthiesen, B., Popovski, P., Sanguinetti, L., & De Carvalho, E. (2021). Reconfigurable intelligent surfaces: A signal processing perspective with wireless applications. https://arxiv.org/pdf/2102.00742 


[6] N. Xie, Z. Li and H. Tan, "A Survey of Physical-Layer Authentication in Wireless Communications," in IEEE Communications Surveys & Tutorials, vol. 23, no. 1, pp. 282-310, Firstquarter 2021, doi: 10.1109/COMST.2020.3042188. https://ieeexplore.ieee.org/document/9279294 

[6] B. Chatterjee, D. Das, S. Maity and S. Sen, "RF-PUF: Enhancing IoT Security Through Authentication of Wireless Nodes Using In-Situ Machine Learning," in IEEE Internet of Things Journal, vol. 6, no. 1, pp. 388-398, Feb. 2019, doi: 10.1109/JIOT.2018.2849324. https://ieeexplore.ieee.org/document/8390918 

[7]  Z. Yang, H. Zhang, H. Zhang, and L. Song, “Reconfigurable intelligent surface-enabled integrated sensing and communication: A sensing-assisted communication framework,” Frontiers in Communications and Networks, vol. 4, Art. no. 1176322, May 2023, doi: 10.3389/frcmn.2023.1176322.  

[8]  I. Matacena and V. d'Alessandro, "Temperature-Dependent Equivalent Circuit Modeling of PiN Diodes for Accurate Electromagnetic Simulations of Reconfigurable Intelligent Surfaces," 2025 31st International Workshop on Thermal Investigations of ICs and Systems (THERMINIC), Naples, Italy, 2025, pp. 1-4, doi: 10.1109/THERMINIC65879.2025.11216901. https://ieeexplore.ieee.org/document/11216901  

[9]  F. Costa and M. Borgese, "Electromagnetic Model of Reflective Intelligent Surfaces," in IEEE Open Journal of the Communications Society, vol. 2, pp. 1577-1589, 2021, doi: 10.1109/OJCOMS.2021.3092217. https://ieeexplore.ieee.org/document/9464298. 

[10]  L. Chen et al., "Cross Deployment of Active and Passive Reconfigurable Intelligent Surfaces (RISs) for Next-Generation Communications," 2022 IEEE 5th International Conference on Electronic Information and Communication Technology (ICEICT), Hefei, China, 2022, pp. 829-831, doi: 10.1109/ICEICT55736.2022.9909015.  https://ieeexplore.ieee.org/document/9909015. 

[11] B. Rana, S.-S. Cho, and I.-P. Hong, “Review paper on hardware of reconfigurable intelligent surfaces,” IEEE Access, vol. 11, pp. 29614–29634, 2023, doi: 10.1109/ACCESS.2023.3261547.  

[12] C. J. Botha and T. Stander, “The effect of temperature variation on the transient response of RF PIN diode limiters for very high frequency applications,” IET Microwaves, Antennas & Propagation, vol. 18, no. 11, pp. 849–859, 2024, doi: 10.1049/mia2.12508.  

[13] K. E. Mortenson, "Analysis of the temperature rise in PIN diodes caused by microwave pulse dissipation," in IEEE Transactions on Electron Devices, vol. ED-13, no. 3, pp. 305-314, March 1966, doi: 10.1109/T-ED.1966.15686. https://ieeexplore.ieee.org/document/1474276. 

[14] Skyworks Solutions, Inc., “SMP1320 series: Low resistance, low capacitance, plastic packaged PIN diodes,” datasheet, document 200047V, Apr. 14, 2026. [Online].  https://www.skyworksinc.com/-/media/CCE07EC094194C8DA3F6D3695A619021.pdf.  

[15] Taizhou Wangling Insulating Materials Factory, “PTFE glass fiber cloth copper clad laminate F4BM, F4BME,” product datasheet, n.d. [Online]. Available: https://www.pcbapeak.com/wp-content/uploads/2023/12/F4BM-F4BME.pdf.  

ChatGPT was also used for general MATLAB help, graphing/formatting, etc.