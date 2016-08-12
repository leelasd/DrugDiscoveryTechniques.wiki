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