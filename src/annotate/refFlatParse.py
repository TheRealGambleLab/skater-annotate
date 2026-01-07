import numpy as np

from copy import deepcopy

from .refFlatFormat import refFlatFile

class GeneInfo:
	def __init__(self,line):
		self.gene = line.gene
		self.name = [line.name]
		self.chrom = line.chrom
		self.strand = line.strand
		self.txstart = [int(line.txStart)]
		self.txend = [int(line.txEnd)]
		
		temp = []
		for x,y in zip(line.exonEnds[:-2],line.exonStarts[1:-1]):
			temp.append((int(x),int(y)))
		self.introns = [*set(temp)]

	def addTranscript(self,line):
		if not (self.gene == line.gene and self.chrom == line.chrom and self.strand == line.strand):
			# NOTE: removed self.name == line.name as a check
			# Gene does not have same properties as other gene.
			return False
		else: 
			# Check line is within current gene (or vis versa)
			#if (min(self.txstart) <= int(line.txStart) <= max(self.txend)) or (min(self.txstart) <= int(line.txEnd) <= max(self.txend)):
				temp = deepcopy(self.name)
				temp.append(line.name)
				self.name = [*set(temp)]

				temp = deepcopy(self.txstart)
				temp.append(int(line.txStart))
				self.txstart = [*set(temp)]
				
				temp = deepcopy(self.txend)
				temp.append(int(line.txEnd))
				self.txend = [*set(temp)]
				
				temp = deepcopy(self.introns)
				for x,y in zip(line.exonEnds[:-2],line.exonStarts[1:-1]):
					temp.append((int(x),int(y)))
				self.introns = [*set(temp)]
				return self
			#else:
			#	return False
	def addUp(self,upstream):
		self.upstream = upstream
	def addDown(self,downstream):
		self.downstream = downstream

def find_neighbor(geneList:dict[str,GeneInfo],errorGenes:dict[str,dict[str,list]]) -> tuple[dict[str,GeneInfo],list[str]]:
	# Preallocate lists for each chromosome and strand in the genome
	genome_chroms = {x: {'+':{'genes':[],'start':[],'end':[]}, '-':{'genes':[],'start':[],'end':[]}} for x in [*set([g.chrom for g in geneList.values()])]}
		
	# Assign gene names and start/end to dictionary
	for n,g in geneList.items():
		genome_chroms[g.chrom][g.strand]['genes'].append(n)
		genome_chroms[g.chrom][g.strand]['start'].append(min(g.txstart))
		genome_chroms[g.chrom][g.strand]['end'].append(max(g.txend))
	for n,d in errorGenes.items():
		for i in range(len(d['chr'])):
			try:
				genome_chroms[d['chr'][i]][d['strand'][i]]['genes'].append(n)
				genome_chroms[d['chr'][i]][d['strand'][i]]['start'].append(d['start'][i])
				genome_chroms[d['chr'][i]][d['strand'][i]]['end'].append(d['end'][i])
			except KeyError: continue # Skip genes with impossible chromosomes, strands, etc...
		
	# Find start/stops
	overlapping_genes = []
	for u in genome_chroms.values():
		for v in u.values():
			g = v['genes']
			if len(g) == 0: continue
			s = np.array(v['start'])
			e = np.array(v['end'])

			# Check if there is any overlap between genomes
			for i in range(len(s)):
				for x,y in zip(s[:i],e[:i]):
					if x <= s[i] < y: overlapping_genes.append(g[i])
					if x < e[i] <= y: overlapping_genes.append(g[i])
				for x,y in zip(s[i+1:],e[i+1:]):
					if x <= s[i] < y: overlapping_genes.append(g[i])
					if x < e[i] <= y: overlapping_genes.append(g[i])
			
			# Find upstream closest gene
			s_sort = np.sort(s) # Sort start sites
			for i in range(len(e)):
				idx = np.searchsorted(s_sort,e[i],'left')
				try:
					if idx == len(s_sort): geneList[g[i]].addDown(-1)
					else: geneList[g[i]].addDown(s_sort[idx])
				except KeyError: continue # g[i] is not in geneList

			# Find downstream closest gene
			e_sort = np.sort(e) # Sort stop sites
			for i in range(len(s)):
				idx = np.searchsorted(e_sort,s[i],'right')
				try:
					if idx == 0: geneList[g[i]].addUp(0)
					else: geneList[g[i]].addUp(e_sort[idx-1])
				except KeyError: continue # g[i] is not in geneList
	return geneList,overlapping_genes

def genomeParse(refFlat):
	genome = refFlatFile(refFlat)
	geneList:dict[str,GeneInfo] = {} # key = gene name; value = [geneInfo,...]
	errorGenes:dict[str,dict[str,list]] = {}
	for line in genome.refFlatLines(): # loop through all genes in refFlat
		# Skip abnormal chromosomes
		if '_hap' in line.chrom: continue
		elif '_random' in line.chrom: continue
		elif 'Un' in line.chrom: continue
		elif '_alt' in line.chrom:continue
		elif '_fix' in line.chrom:continue
		elif '/' in line.gene: continue # Skip gene names that will cause file format errors
		elif line.gene in errorGenes:
			errorGenes[line.gene]['chr'].append(line.chrom)
			errorGenes[line.gene]['strand'].append(line.strand)
			errorGenes[line.gene]['start'].append(int(line.txStart))
			errorGenes[line.gene]['end'].append(int(line.txEnd))
		elif line.gene not in geneList:
			geneList[line.gene] = GeneInfo(line)
		else:
			# Decided to just add all genes of identical name to the same transcript
			# This method could fail if two smaller genes which don't overlap are given before the longer transcript which overlaps with both. There would be different solutions depending on the order.
			#addCheck = False 
			#for x in geneList[line.gene]: 
			#	if x.addTranscript(line): #check if able to add gene
			#		addCheck = True
			#		break
			#if not addCheck:
			#	geneList[line.gene].append(GeneInfo(line))
			if not geneList[line.gene].addTranscript(line):
				errorGenes[line.gene] = {}
				errorGenes[line.gene]['chr'] = [line.chrom,geneList[line.gene].chrom]
				errorGenes[line.gene]['strand'] = [line.strand,geneList[line.gene].strand]
				errorGenes[line.gene]['start'] = [int(line.txStart),min(geneList[line.gene].txstart)]
				errorGenes[line.gene]['end'] = [int(line.txEnd),max(geneList[line.gene].txend)]
				del geneList[line.gene]
	
	# Find neighboring genes
	geneList,overlapping_genes = find_neighbor(geneList,errorGenes)

	# Update errorGenes with overlapping genes
	for x in list(overlapping_genes):
		if x not in errorGenes.keys():
			errorGenes[x] = {'chr':[geneList[x].chrom],'strand':[geneList[x].strand],'start':[min(geneList[x].txstart)],'end':[max(geneList[x].txend)]}
			del geneList[x]

	return geneList,errorGenes