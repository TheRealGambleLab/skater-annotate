import yaml
import pickle
import logging
import numpy as np
import pandas as pd

from pathlib import Path

from formats import GeneSimple
from loadSkater.bam import getReads, findIntrons

from .refFlatParse import genomeParse,find_neighbor

def read_cps(path:str|Path,min_reads:int = 1):
	dataframe = pd.read_csv(path,sep='\t')
	out = {c:df['PAS_pos'].to_numpy()[df['reads_count'].to_numpy()>=min_reads]for c,df in dataframe.groupby(['chromosome','strand'])}
	return out

def annotate(refFlat_path:str|Path,out_path:str|Path,cps_path:str|Path,intron_path:str|Path,use_annotated_introns:bool=False,merge_cps:bool=False,min_intron_reads:int=2,min_intron_distance:int=50,min_intron_fraction:float=0.05,max_cps_distance:int=1000) -> None:
	logger = logging.getLogger('__main__')

	# Parse Genome
	genome,errors = genomeParse(refFlat_path)
	logger.info('Parsed Genome')

	if cps_path != None:
		logger.info('Reading CPS')
		# Read in file of cps annotations
		cps_dict = read_cps(cps_path)

		# Iterate over all genes
		for gene in genome.values():
			logger.debug(gene.gene)
			# Get positions of CPS on gene's chromosome from dictionary
			try: pos = cps_dict[(gene.chrom,gene.strand)]
			except KeyError: continue
			
			# Subset by strand
			if gene.strand == '+':
				# Find TES within the bounds of the gene (plus max_cps_distance downstream)
				tes = pos[np.logical_and(pos>min(gene.txstart),pos<(max(gene.txend)+max_cps_distance))]

				# Save CPS is present
				if len(tes) > 0:
					if merge_cps: gene.txend += [i for i in tes]
					else: gene.txend = [i for i in tes]
					gene.txend.sort()

			else: # Repeat process for - strand genes
				tss = pos[np.logical_and(pos>(min(gene.txstart)-max_cps_distance),pos<max(gene.txend))]
				if len(tss) > 0:
					if merge_cps: gene.txstart += [i for i in tss]
					else: gene.txstart = [i for i in tss]
					gene.txstart.sort()
		
		# Update bounds using new CPS annotations
		logger.info('Update neighbors')
		genome,overlaps = find_neighbor(genome,errors)
		for g in overlaps:
			if g in genome.keys():
				del genome[g]

	if intron_path != None:
		logger.info('Reading introns')
		# Iterate through each gene in the genome
		for gene in genome.values():
			logger.debug(gene.gene)
			# Get all reads for the gene
			try: reads = getReads(str(intron_path),gene.chrom,gene.strand,min(gene.txstart),max(gene.txend))
			except ValueError: 
				try: reads = getReads(str(intron_path),gene.chrom[3:],gene.strand,min(gene.txstart),max(gene.txend))
				except ValueError: continue
			if len(reads) == 0: continue

			# Find the introns
			introns = findIntrons(str(intron_path),reads,min(gene.txstart),max(gene.txend),min_intron_distance,min_intron_reads,min_intron_fraction)
			# Save introns to gene
			if len(introns) > 0:
				if use_annotated_introns: gene.introns = gene.introns + introns
				else: gene.introns = introns
	
	# Find valid introns and sort:
	for gene in genome.values():
		gene.introns = [i for i in set(gene.introns) if abs(i[1] - i[0]) > min_intron_distance]
		gene.introns.sort()

	# Convert data over to dataframe
	logger.info('Creating dataframe')
	data = []
	for x in genome.values():
		for t in x.txstart: 
			data.append({'chromosome':x.chrom,'start':x.upstream,'stop':t,'gene':x.gene,'strand':x.strand,'type':'txstart'})
		for t in x.txend:
			data.append({'chromosome':x.chrom,'start':t,'stop':x.downstream,'gene':x.gene,'strand':x.strand,'type':'txend'})
		for i in x.introns:
			data.append({'chromosome':x.chrom,'start':i[0],'stop':i[1],'gene':x.gene,'strand':x.strand,'type':'intron'})
	df = pd.DataFrame(data)
	df.to_csv(out_path,sep='\t',index=False)

def unpack_genome(dataframe:pd.DataFrame) -> dict[str,GeneSimple]:
	genome = {}
	for gene,df in dataframe.groupby('gene'):
		# Get gene's chromosome
		chrom = df['chromosome'].unique()
		if len(chrom) > 1: continue
		else: chrom = chrom[0]
		
		# Get gene's strand
		strand = df['strand'].unique()
		if len(strand) > 1: continue
		else: strand = strand[0]
		
		# Get genes TSS and upstream neighbor
		upstream = min(df[df['type'] == 'txstart']['start'].unique())
		txstart = df[df['type'] == 'txstart']['stop'].unique()
		
		# Get gene's TES and downstream neighbor
		txend = df[df['type'] == 'txend']['start'].unique()
		downstream = max(df[df['type'] == 'txend']['stop'].unique())
		
		# Get introns
		introns = [(row['start'],row['stop']) for i,row in df[df['type'] == 'intron'].iterrows()]
		
		# Save information to genome
		genome[gene] = GeneSimple(str(gene),chrom,strand,upstream,txstart,introns,txend,downstream)
	return genome

def dumpGenome(df_path:Path,out_path:Path) -> None:
	logger = logging.getLogger('__main__')
	df = pd.read_csv(df_path,sep='\t')
	logger.debug('read dataframe')

	genome = unpack_genome(df)
	logger.debug('unpacked genome')

	out_path.parent.mkdir(parents=True,exist_ok=True)
	with open(out_path,'wb') as file:
		pickle.dump(genome,file)
	logger.debug('done')
	