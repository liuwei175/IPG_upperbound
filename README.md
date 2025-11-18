Read this file first:

To generate all the figures for the paper, run the script run_this_file.m. All generated figures will be saved in the fig folder.

The script contains three nested loops. The variables are defined as follows:
1. dnum: problem size, selected from [100,1000,2000];
2. kappaAindex: indicates the condition number, chosen from [2, 10,100,10000];
3. rhonum: denotes the value of \rho, selected from [0.1, 1, 5].

For each parameter combination, the script generates:
1. A .mat file that stores all the data required to plot the figure;
2. A corresponding .eps file that contains the figure used in the paper.
3. A corresponding .pdf file.

These files are named according to the following pattern:
filename = ['./fig/kappa' num2str(1/kappaA) 'L' num2str(LFF) 'd' num2str(dnum) '.mat/eps/pdf'];
Here, 1/kappaA corresponds to the condition number, LFF is defined as 10 × \rho, dnum is dnum itself.

-------------------------------------------------------------------------------------------------------------------------------------------------------

The methods that we compare to PG-RPD (our proposed method) are named as: ADMM and PALM. The Matlab script names for these methods are named accordingly. 

