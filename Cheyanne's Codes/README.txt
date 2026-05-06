Flow: 
1) Run honeycomb.mac
2) Run NeutronFlux.C using output file from honeycomb.mac as argument to analyze flux counter info
3) Run CombineTrees
4) Run FlattenJagged.C using output file fom CombineTrees as argument to flatten jagged arrays
5) Run ApplyCuts.C on output from FlattenJagged.C as argument for analysis, will make histograms and survival table