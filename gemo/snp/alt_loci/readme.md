# Generation of a .bed File with Alternate Loci Locations

Two `.bed` files containing information about alternate loci were generated. One file was created based on GRCh37 and the other based on GRCh38.

https://genome.ucsc.edu/cgi-bin/hgTables?hgsid=2483779463_qzgWbVTGTAoREK1NyTM9AYGmYAXB&clade=mammal&org=Human&db=hg38&hgta_group=map&hgta_track=altSeqLiftOverPsl&hgta_table=chromInfo&hgta_regionType=genome&position=chr7%3A155%2C799%2C529-155%2C812%2C871&hgta_outputType=primaryTable&hgta_outFileName=

### Cleaning Procedure (Jupyter notebook on GitHub)

The cleaning process consisted of:

- Removing duplicate rows  
- Removing fragments of length 0  
- Keeping only chromosomes 1–22, X, and Y  
- Reducing the list to the simplest form of the `.bed` format  

The main aim was to delete these regions during WGS filtering. **NOT USED**.
