# MP2RAGE EPG Simulations
Extended Phase Graph (EPG) Simulations of the MP2RAGE Sequence including T2 relaxation, diffusion, radio frequency spoiling, and B1+ variability.
Transverse magnetization is not assumed to be zero but is fed into the next run as an input.

The main file `MP2RAGE_sd.m` provides simulations of the MP2RAGE sequence signal behaviour using EPG Simulations. MP2RAGE sequence is described in this reference: Marques JP, Kober T, Krueger G, van der Zwaag W, Van de Moortele PF, Gruetter R. MP2RAGE, a self bias-field corrected sequence for improved segmentation and T1-mapping at high field. Neuroimage. 2010;49:1271-1281.  

## Dependencies 
The `MP2RAGE_sd.m` requires `EPG_GRE2.m` and `EPG_GRE3.m` (modified from the original `EPG_GRE.m`) and the **EPG-X functions** which are available at [https://github.com/mriphysics/EPG-X].
With this repository and the EPG-X functions on the MATLAB path, simulations for WM, GM, and CSF can be run using `run_mp2rage_sd.m`.

## Inputs ##
- `TR` is the repetition time of the GRE blocks.
- `number_of_reps` is the total number of repetitions of the MP2RAGE to reach steady state.
- `T1`, `T2`, `PD` are the relaxation parameters and proton density.
- `PE_steps` would for instance be 192 for 256 "partitions" (PE-steps in the innermost acquisition loop) with a partial Fourier factor of 6/8.

There are **some lines in the MP2RAGE_sd function that might need modification** for different simulations which are: 
- line 38 for inversion efficiency;
- line 39 for `b1_scale` (B1+); 
- line 40 for initial phase in the RF phase cycling; 
- line 42 for k-space centre; 
- lines 44-48 for `TR_MP2RAGE`/`TI2`/`TI1`/`FA2`/`FA1`;  
- line 56 or 57 should be commented depending on partial Fourier; 
- lines 148-150-152 if PD values different than 0.69, 0.82 or 1 are used for WM/GM/CSF;
- and line 164 is for the name of the mat file saved from the simulations.

## Outputs ##
- It will produce files ending with the B1+ scale (for instance 1P2 for 120% B1+).
- The outputs `all_F0` will be the signals. For instance, for `FA1` and `FA2` changing from 1 to 10 degrees independently, `all_F0` will be a 1 x 100 cell array. 
- For the current case, each cell will be of size 197 x 10 where 
197 corresponds to 192 + 5. 192 is resulting from 256 "partitions" * 6/8 with the partial Fourier and 5
is the result of storing the flip angles scaled by the B1+ and the `TI1`/`TI2`/`TR_MP2RAGE` times in the first 5 columns. 
- Partitions is the number of PE steps in the innermost acquisition loop.
- The signal evolution for the TI2 signal is stored in the last column starting from the 6th element so the k-space centre for this case will be (192/3 + 1) + 5 = 70th element of that column and the TI1 signal is stored in the penultimate column.

## Citation
If you use or find the MP2RAGE simulation code helpful in your work, we would greatly appreciate a citation to the references below:

## Primary References (for this code)
1. Dokumacı AS, Aitken FR, Sedlacik J, et al. Simultaneous Optimization of MP2RAGE T1-weighted (UNI) and FLuid And White matter Suppression (FLAWS) brain images at 7T using Extended Phase Graph (EPG) Simulations. Magn Reson Med. 2023;89:937-950. doi: 10.1002/mrm.29479.
2. Malik S, Teixeira RPAG, Hajnal JV. Extended phase graph formalism for systems with magnetization transfer and exchange. Magn Reson Med. 2018;80:767-779. 
3. Malik S. (2017, August 8). mriphysics/EPG-X: First public version (Version v1.0). Zenodo. http://doi.org/10.5281/zenodo.840023
## Optional References (foundational theory) ##
The references for the EPG theory are:
1. Hennig J. Echoes - how to generate, recognize, use or avoid them in MR-imaging sequences. Part I. Concepts Magn Reson. 1991;3:125-143. 
2. Hennig J. Echoes - how to generate, recognize, use or avoid them in MR-imaging sequences. Part II. Concepts Magn Reson. 1991;3:179-192. 
3. Weigel M. Extended phase graphs: dephasing, RF pulses, and echoes - pure and simple. J Magn Reson Imaging. 2015;41:266-295.


