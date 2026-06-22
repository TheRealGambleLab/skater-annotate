import logging
import numpy as np
import pandas as pd

from pathlib import Path

from loadSkater.bam import getReadPairs, findIntrons

from .refFlatParse import genomeParse,find_neighbor

def read_cps(path:str|Path,min_reads:int = 1):
	dataframe = pd.read_csv(path,sep='\t')
	out = {c:df['PAS_pos'].to_numpy()[df['reads_count'].to_numpy()>=min_reads]for c,df in dataframe.groupby(['chromosome','strand'])}
	return out

def annotate(refFlat_path:str|Path,out_path:str|Path,cps_path:str|Path,intron_path:Path,use_annotated_introns:bool=False,merge_cps:bool=False,min_intron_reads:int=2,min_intron_distance:int=50,min_intron_fraction:float=0.05,max_cps_distance:int=1000) -> None:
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
			try: read_dict = getReadPairs(intron_path,gene.chrom,gene.strand,min(gene.txstart),max(gene.txend))
			except ValueError: 
				try: read_dict = getReadPairs(intron_path,gene.chrom[3:],gene.strand,min(gene.txstart),max(gene.txend))
				except ValueError: continue
			reads = [x for y in read_dict.values() for x in y]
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
