# finalprojectcode
The final project coding for python scripts and rstudio scripts. The scripts analyze and report on the homologies of various plants and the expansin genes from the arabadopsis thaliana plant. Then the rstudio script creates a scatter plot, and a model of the growth and expansin CNV of each plant plus gives the p-value. 

gatherplantinformation.py gathers Arabidopsis thaliana refseq and runs the query on how many expansin genes are in the genome, plus counts them and saves a fasta file with all the queries.
plantsofinquiry.py gathers the refseq genomes on the plants to be looked at and compared with homology of the expansin genes from Arabidopsis thaliana. it saves the fasta files to your computer.
runhomologyonplants.py runs the homology tool from blast on (my) computer to compare homologies and saves the files in a summary table to your computer
rscriptforgraphsandtalbes.R uses this summary and adds the growth per year column to the table and runs a model to find the p-value. it also creates a scatter plot of the number of expansin genes in each query. 
NOTE: the weeds in the rscript do not have more than their monthly growth catalogued in the growth per year. this is because the weeds stop growing after a certain height. we never see weeds 100ft tall do we? no. so it would be unfair to include an unbelievable height in the data. 
