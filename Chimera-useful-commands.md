Welcome to the DrugDiscoveryTechniques wiki!

## Chimera Commands

```
$ load abcd.pdb
$ sym group biomt ## To create bio-assembly of homo-n-mers
$ sel #0 & ~#0:LIG ## To select the complete model except Ligand
$ define axis radius 0.5 sel ## To create an axis for the model
$ angle a1 a2 ## To calculate the angle between two axis defined 
```

## Preparing for Autodock 

for splitting the file and then renaming them to ZINC files
```
$ csplit --digits=2  --quiet --prefix=outfile DAAAML.pdbqt "/ENDMDL/+1" "{*}"
$ for i in `ls outfile*`; do nn=`grep ZINC $i|awk '{print $4}'`; mv -f $i "$nn".pdbqt ; done
```

<script src="https://gist.github.com/leelasd/08ba3592fe1829fdec2a.js"></script>