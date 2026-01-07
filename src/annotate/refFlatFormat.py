class refFlatLine:
    def __init__(self,line:str):
        temp = line.split("\n")[0].split("\t")
        self.gene = temp[0]
        self.name = temp[1]
        self.chrom = temp[2]
        self.strand = temp[3]
        self.txStart = temp[4]
        self.txEnd = temp[5]
        self.cdsStart = temp[6]
        self.cdsEnd = temp[7]
        self.exonCount = temp[8]
        self.exonStarts = temp[9].split(",")
        self.exonEnds = temp[10].split(",")

class refFlatFile:
    def __init__(self,refFlatFile:str):
        self.refFlatFile = refFlatFile
    
    def refFlatLines(self):
        refFlatFile = open(self.refFlatFile)
        refFlatFile.readline()
        for line in refFlatFile:
            yield(refFlatLine(line))

    def refFlatGenes(self,output="geneName"):
        refFlatFile = open(self.refFlatFile)
        refFlatFile.readline()
        firstRecord = refFlatLine(refFlatFile.readline())
        recordList = [firstRecord]
        currentGene = firstRecord.gene
        while True:
            line = refFlatFile.readline()
            if line:
                info = refFlatLine(line)
                gene = info.gene
                if gene == currentGene:
                    recordList.append(info)
                    continue
                else:
                    if output == "geneName":
                        yield(recordList[0].gene)
                    else:
                        yield(recordList)
                    recordList = [info]
                    currentGene = gene
            else:
                if output == "geneName":
                    yield(recordList[0].gene)
                    break
                else:
                    yield(recordList)
                    break

    def geneInfoDict(self)-> dict[str,tuple[str,str]]:
        geneInfo:dict[str,tuple[str,str]] = dict()
        #key = gene, value = (chrom,strand)
        for line in self.refFlatLines():
            geneInfo[line.gene] = (line.chrom,line.strand)
        return geneInfo

    def firstExonLength(self) -> dict[str,int]:
        firstExons:dict[str,int] = dict()
        # key = gene, value = length of first exon
        for line in self.refFlatLines():
            if line.strand == "+":
                length = int(line.exonEnds[0]) - int(line.exonStarts[0])
                firstExons[line.gene] = length
            else:
                length = int(line.exonEnds[-2]) - int(line.exonStarts[-2])
                firstExons[line.gene] = length
        return(firstExons)

    def lastExonLength(self) -> dict[str,int]:
        lastExons:dict[str,int] = dict()
        # key = gene, value = length of first exon
        for line in self.refFlatLines():
            if line.strand == "+":
                length = int(line.exonEnds[-2]) - int(line.exonStarts[-2])
                lastExons[line.gene] = length
            else:
                length = int(line.exonEnds[0]) - int(line.exonStarts[0])
                lastExons[line.gene] = length
        return(lastExons)

    def tssDict(self)-> dict[str,list[int]]:
        tss:dict[str,set[int]] = dict()
        #key = gene, value = [sorted list of tss]
        for line in self.refFlatLines():
            if line.strand == "+":
                try:
                    tss[line.gene].add(int(line.txStart))
                except KeyError:
                    tss[line.gene] = set()
                    tss[line.gene].add(int(line.txStart))
            else:
                try:
                    tss[line.gene].add(int(line.txEnd))
                except KeyError:
                    tss[line.gene] = set()
                    tss[line.gene].add(int(line.txEnd))
        return({k:sorted(list(v)) for k,v in tss.items()})