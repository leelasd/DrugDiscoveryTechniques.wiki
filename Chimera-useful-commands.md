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

## Conformer Focusing 

Once autodock is done top 20% of ligands are chosen and correction due to conformer focusing is performed. For more information of conformer focusing please see 

This code is in Chimera to make RMSD calculations of ligand conformers easy. 

```python
import chimera
from chimera import runCommand as rc
from chimera.replyobj import status
import glob

conf_files = glob.glob('CONF/ZINC*_cs_*.pdb')
prefix1 = conf_files[0].split('/')[1]
prefix2 = prefix1[0:12]
print prefix2
tot_confs = len(conf_files)
rc("open S1/out_s1_ligand_1.pdb")
rc("open S2/out_s2_ligand_1.pdb")
rc("open S3/out_s3_ligand_1.pdb")
for num in range(tot_confs):
        rc("open CONF/" +'%s_cs_%d.pdb'%(prefix2,num))

rc("select H")
rc("delete sel")
for num in range(tot_confs):
        rc("match #%d #0"%(num+3))
for num in range(tot_confs):
        rc("match #%d #1"%(num+3))
for num in range(tot_confs):
        rc("match #%d #2"%(num+3))

```
Use `chimera --nogui ` to run  this code. 

Results got from  the RMSD calculation is used to find out best matching conformer with Bound conformation. This analysis and final correction is done using code below. 

```python
import pandas as pd
import os
import numpy as np
rms_f = open('log_rmsd','r').readlines()
rmsd = []
[rmsd.extend((rms_f[n].strip(),rms_f[n+2].strip())) for n in range(len(rms_f)) if 'Executing match' in rms_f[n]]
pair = []
for n in range(len(rmsd)/2):
        pair.append((int(rmsd[2*n].split()[2][3:-2]),int(rmsd[2*n].split()[3][2:-3]),float(rmsd[2*n+1].split()[-2])))
#for line in rmsd: print line
df_rmsd = pd.DataFrame(pair,columns=['Conf','Bound','RMSD'])
df_rmsd.Bound = df_rmsd.Bound +1
df_rmsd.Conf = df_rmsd.Conf - 2
conf = pd.read_csv('ZINC29590302.cs.csv',index_col=False)
conf.energy = conf.energy -conf.energy[0]
conf['P_conf'] = [np.exp(-(ene)/0.593) for ene in conf.energy]
b_lnZ=np.log(np.sum(conf.P_conf))*0.593
#print b_lnZ
s1_best = df_rmsd[df_rmsd.Bound==1].sort_values(['RMSD']).iloc[0]['Conf']
s2_best = df_rmsd[df_rmsd.Bound==2].sort_values(['RMSD']).iloc[0]['Conf']
s3_best = df_rmsd[df_rmsd.Bound==3].sort_values(['RMSD']).iloc[0]['Conf']
#print s1_best, s2_best, s3_best
corr={}
corr[1]= float(conf[conf.conformer==int(s1_best)]['energy'])+b_lnZ
corr[2]= float(conf[conf.conformer==int(s2_best)]['energy'])+b_lnZ
corr[3]= float(conf[conf.conformer==int(s3_best)]['energy'])+b_lnZ
affinity = pd.read_csv('dat_affinity_best.csv',delim_whitespace=True,names=['S','AFF'],header=None)
aff_dict = affinity.set_index(['S'])['AFF']
print 'ZINC29590302', 'S1',aff_dict[1] , corr[1],aff_dict[1] + corr[1]
print 'ZINC29590302', 'S2',aff_dict[2] , corr[2],aff_dict[2] + corr[2]
print 'ZINC29590302', 'S3',aff_dict[3] , corr[3],aff_dict[3] + corr[3]
```

## OpenBabel commands

for finding similarity between bound ligand and the zinc database 
```
obabel ../../../BINDERS/C2E.sdf *.sdf -ofpt -xfFP3
obabel ../../../BINDERS/C2E.sdf -ofpt -xs -xfFP4 -ofs  ## TO save the fingerprint file
```

## Fingerprints and Clustering 

https://iwatobipen.wordpress.com/2016/03/13/jp-clustering-with-python-and-rdkit/

https://github.com/llazzaro/jarvispatrick

https://nbviewer.jupyter.org/github/tentrillion/ipython_notebooks/blob/master/genetic_vs_chemical_distance_try_2.ipynb

https://nbviewer.jupyter.org/github/tentrillion/ipython_notebooks/blob/master/hierarchical_clustering_of_chemical_structures.ipynb

https://nbviewer.jupyter.org/github/tentrillion/ipython_notebooks/blob/master/smarts_queries_in_rdkit.ipynb

https://nbviewer.jupyter.org/github/tentrillion/ipython_notebooks/blob/master/dbscan_with_unequal_cluster_sizes.ipynb

https://nbviewer.jupyter.org/github/tentrillion/ipython_notebooks/blob/master/chemical_similarity_in_python.ipynb

https://nbviewer.jupyter.org/github/tentrillion/ipython_notebooks/blob/master/analyzing_structures_of_SGTC_compound_libraries.ipynb

https://nbviewer.jupyter.org/github/tentrillion/ipython_notebooks/blob/master/analyzing_structures_of_SGTC_compound_libraries.ipynb