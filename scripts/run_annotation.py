import yaml
import logging
import argparse

from annotate import annotate

def main():
	logger = logging.getLogger(__name__)
	hdr = logging.StreamHandler()
	fmt = logging.Formatter('%(asctime)s\t%(message)s','%Y-%m-%d %H:%M:%S')
	hdr.setFormatter(fmt)
	logger.addHandler(hdr)
	logger.setLevel('DEBUG')

	parser = argparse.ArgumentParser()
	parser.add_argument('--refFlat','-r',default=None,help='path to annotation refflat')
	parser.add_argument('--config','-c',default=None,help='path to config file')
	parser.add_argument('--output','-o',default=None,help='path to output tsv')
	parser.add_argument('--cps','-c',default=None,help='path to CPS annotation file')
	parser.add_argument('--intron','-i',default=None,help='path to bed file for intron definition')
	parser.add_argument('--use_annotated_introns',action='store_true',help='use refflat intron annotations')
	parser.add_argument('--merge_cps',action='store_true',help='keep both refflat and cps file annotations')
	parser.add_argument('--min_intron_reads',default=2,type=int,help='minimum number of reads required to support an intron definition')
	parser.add_argument('--min_intron_distance',default=50,type=int,help='minimum distance required to define an intron')
	parser.add_argument('--min_intron_fraction',default=0.05,type=float,help='minimum fraction of total junctions to define intron')
	args = parser.parse_args()

	if args.config != None:
		with open(args.config,'r') as file:
			config = yaml.safe_load(file)
		annotate(config['annotation']['refFlat'],config['files']['annotation'],config['annotation']['cps_path'],config['files']['RNA-seq'],config['annotation']['use_annotated_introns'],config['annotation']['merge_cps'],config['parser']['intron']['min_reads'],config['parser']['intron']['min_length'],config['annotation']['min_intron_fraction'])
	else:
		annotate(args.refFlat,args.output,args.cps,args.intron,args.use_annotated_introns,args.merge_cps,args.min_intron_reads,args.min_intron_distance,args.min_intron_fraction)

if __name__ == '__main__':
	main()