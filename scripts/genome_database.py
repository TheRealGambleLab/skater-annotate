import yaml
import logging
import argparse

from loadSkater.genome import dumpGenome

from pathlib import Path 

def main():
	logger = logging.getLogger(__name__)
	hdr = logging.StreamHandler()
	fmt = logging.Formatter('%(asctime)s\t%(message)s','%Y-%m-%d %H:%M:%S')
	hdr.setFormatter(fmt)
	logger.addHandler(hdr)
	logger.setLevel('DEBUG')

	parser = argparse.ArgumentParser()
	parser.add_argument('--annotation','-a',default=None,help='path to annotation tsv')
	parser.add_argument('--output','-o',default=None,help='path to output database file')
	parser.add_argument('--config','-c',default=None,help='path to config file')
	args = parser.parse_args()

	if args.config != None:
		with open(args.config,'r') as file:
			config = yaml.safe_load(file)
		out_path = Path(config['output']['directory'])/'temp/genome.db'
		annotation_path = Path(config['files']['annotation'])
	else:
		annotation_path = Path(args.annotation)
		out_path = Path(args.output)

	dumpGenome(annotation_path,out_path)

	
if __name__ == '__main__':
	main()