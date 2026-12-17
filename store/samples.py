"""Makes the files for the store pictures from entries of the PDB archive (CC0 1.0, wwpdb.org/about/usage-policies).
usage: samples.py FOLDER_WITH_DOWNLOADS OUT_FOLDER
Needs from files.rcsb.org: 4HHB.cif, 1EMA.pdb, 1BNA.pdb and lig_XXX.sdf (ligands/download/XXX_ideal.sdf)."""
import sys,shutil,pathlib
src,out=map(pathlib.Path,sys.argv[1:]); out.mkdir(parents=True,exist_ok=True)
for a,b in (('4HHB.cif','1_hemoglobin_4HHB.cif'),('1EMA.pdb','2_GFP_1EMA.pdb'),('1BNA.pdb','4_DNA_1BNA.pdb')): shutil.copy(src/a,out/b)
# name by us; formula and weight as in the entry of the component
L=[('AIN','Aspirin','C9 H8 O4',180.157),('TYL','Paracetamol','C8 H9 N O2',151.163),('CFF','Caffeine','C8 H10 N4 O2',194.191),('STI','Imatinib','C29 H31 N7 O',493.603),
   ('IBP','Ibuprofen','C13 H18 O2',206.281),('ATP','ATP','C10 H16 N5 O13 P3',507.181),('BTN','Biotin','C10 H16 N2 O3 S',244.311),('NAG','N-acetylglucosamine','C8 H15 N O6',221.208),
   ('VIA','Sildenafil','C22 H30 N6 O4 S',474.576),('RIT','Ritonavir','C37 H48 N6 O5 S2',720.944)]
t=''
for k,n,f,w in L:
    l=(src/f'lig_{k}.sdf').read_text().splitlines(); l=l[:l.index('M  END')+1]; l[0]=n
    t+='\n'.join(l)+f'\n> <PDB code>\n{k}\n\n> <Formula>\n{f}\n\n> <Weight>\n{w}\n\n$$$$\n'
(out/'3_molecules.sdf').write_text(t)
# two faults put in on purpose
l=(src/'1BNA.pdb').read_text().splitlines(); n=[i for i,x in enumerate(l) if x.startswith('ATOM')]
l[n[40]]=l[n[40]][:30]+'   **.***'+l[n[40]][39:]; l[n[99]]=l[n[99]][:44]
(out/'5_faults.pdb').write_text('\n'.join(l)+'\n')
