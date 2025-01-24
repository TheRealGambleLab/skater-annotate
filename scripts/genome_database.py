import logging
import argparse

from annotate import dumpGenome

def main():
	logger = logging.getLogger(__name__)
	hdr = logging.StreamHandler()
	fmt = logging.Formatter('%(asctime)s\t%(message)s','%Y-%m-%d %H:%M:%S')
	hdr.setFormatter(fmt)
	logger.addHandler(hdr)
	logger.setLevel('DEBUG')

	parser = argparse.ArgumentParser()
	parser.add_argument('--annotation','-a',help='path to annotation tsv')
	parser.add_argument('--output','-o',help='path to output database file')
	args = parser.parse_args()

	dumpGenome(args.annotation,args.output)

	
if __name__ == '__main__':
	main()