atg_start = [ 'ATG' ]
xtg_start = [ 'ATG', 'TTG' ]
stop_codons = ['TAA', 'TAG', 'TGA' ]
min_orf_length = 300


def calc_frame_score(first):
    return first % 3 + 1

# reads file in and skips the first line
def readfile(filename, maxGenomeLength):
    infile = open(filename, 'r')
    genome = infile.read(maxGenomeLength)

    lines = genome.split('\n')

    genelines = []

    for line in lines:
        
        if len(line)>0 and line[0] != '>':
            genelines.append(line.strip())
            
    # join to return a string
    return "".join(genelines)


def find_start_codon(genome, start_pos, start_codons):
    for i in range(start_pos, len(genome), 1):
        # i, i+2, i+3 = ATG or TTG
        if genome[i:i+3] in start_codons:
            return i
    return -1
    # a check that it's working
    
def find_stop_codon(genome, start_pos):
    # step 3 since start codon is found
    for i in range(start_pos, len(genome), 3):
        codon = genome[i:i+3]
        #print(codon)
        if codon in stop_codons:
            return i
    return -1
        

def find_orf(genome, start_pos, start_codons):
    start = find_start_codon(genome, start_pos, start_codons)
    stop = find_stop_codon(genome, start+3)

    return (start, stop)

def is_valid_orf(orf):
    # checking that algorithm is still working
    if orf[0] == -1 or orf[1] == -1:
        return False
    else:
        return True

def run_experiment(xp_name, start_codons):
    filename = "prediction."+xp_name+".txt"
    outfile = open(filename,"w")
    pos = 0
    orf_count = 0
    while pos<len(genome):
        #print(pos)
        orf = find_orf(genome, pos, start_codons)
        first = orf[0]
        last = orf[1]
        # TODO: Check it found an orf
        if is_valid_orf(orf):
            #print("Found ORF")
            orf_count += 1

            if last-first >= min_orf_length:
                frame = calc_frame_score(first)
                orfnum = "orf" + "{:05d}".format(orf_count)
                some_score = "0.0"
                # Once we have an ORF, we write it to the output file
                glimmer3_entry = [orfnum, str("{:05d}".format(first)), str("{:05d}".format(last)), str(frame), some_score]
                glimmer3_str = ",".join(glimmer3_entry)
                #print(glimmer3_str)
                outfile.write(glimmer3_str+"\n")
                pos = last + 1
            else:
                pos = first + 1
        else:
            break
    outfile.close()

def refXtract(filename,maxGenomeLength):
    infile = open(filename, 'r')
    
    lines = infile.readlines()
    
    glimmerlines = []

    refstart = []

    refstop = []

    for line in lines:
        #skip the first line
        if len(line)>0 and line[0] != '>':
            glimmerlines.append(line)
    for line in glimmerlines:       
        columns = line.split()
        start = columns[1]
        stop = columns[2]
        if int(start) <= maxGenomeLength and int(stop) <= maxGenomeLength:
            refstart.append(int(start))
            refstop.append(int(stop))
    #print(len(refstart))
        
    return refstart, refstop

def testXtract(filename):
    infile = open(filename, 'r')
    
    lines = infile.readlines()
    
    teststart = []

    teststop = []

    for line in lines:       
        columns = line.split(',')
        start = columns[1]
        stop = columns[2]
        teststart.append(int(start)+1)
        teststop.append(int(stop)+3)
    #print(len(teststart))
        
    return teststart, teststop

def Performance(ref, test, name):
    real = set(ref)
    pred = set(test)
    # in both
    TF = len(real & pred)
    # in real and not pred
    FN = len(real - pred)
    #in pred but not real
    FP = len(pred - real)
    
    Sn = TF / (TF + FN)
    
    Sp = TF / (TF + FP)
    
    Fs = (2 * Sn * Sp) / (Sn + Sp)
    
    print(name, ": TF=", TF, "FN=", FN, "FP=", FP)
    return Sn, Sp, Fs

def refXtractNucleo(filename):
    infile = open(filename, 'r')
    lines = infile.readlines()
    glimmerlines = []
    nucleotides = []


    for line in lines:
        
        if len(line)>0 and line[0] != '>':
            glimmerlines.append(line)
    for line in glimmerlines:       
        columns = line.split()
        start = columns[1]
        stop = columns[2]
        allNucleotides = range(int(start),int(stop)+1)
        nucleotides.extend(allNucleotides)
    return nucleotides

def testXtractNucleo(filename):
    infile = open(filename, 'r')
    lines = infile.readlines()
    nucleotides = []

    for line in lines:       
        columns = line.split(',')
        start = columns[1]
        stop = columns[2]
        allNucleotides = range(int(start),int(stop)+1)
        nucleotides.extend(allNucleotides)
    return nucleotides

def table(label, Sn1, Sp1, Fs1, Sn2, Sp2, Fs2, Sn3, Sp3, Fs3):
    print(f"{label:10} {Sn1:>8.2f} {Sp1:>8.2f} {Fs1:>8.2f} {Sn2:>8.2f} {Sp2:>8.2f} {Fs2:>8.2f} {Sn3:>8.2f} {Sp3:>8.2f} {Fs3:>8.2f}")

genome = readfile("NC_003997.txt",50000)
run_experiment("ATG", atg_start)
run_experiment("XTG", xtg_start)

refstart, refstop = refXtract('NC_003997.GLIMMER3.txt', 50000)

testAstart, testAstop = testXtract('prediction.ATG.txt')

testXstart, testXstop = testXtract('prediction.XTG.txt')

refNucl = refXtractNucleo('NC_003997.GLIMMER3.txt')
testANucl = testXtractNucleo('prediction.ATG.txt')
testXNucl = testXtractNucleo('prediction.XTG.txt')

asn1, asp1, afs1 = Performance(refstart,testAstart, 'ATG Start')
asn2, asp2, afs2 = Performance(refstop,testAstop, 'ATG Stop')
xsn1, xsp1, xfs1 = Performance(refstart,testXstart, 'XTG Start')
xsn2, xsp2, xfs2 = Performance(refstop,testXstop, 'XTG Stop')

nucSn, nucSp, nucFs = Performance(refNucl,testANucl,'ATG Nucleo')
XnucSn, XnucSp, XnucFs = Performance(refNucl,testXNucl, 'XTG Nucleo')

print(f"{'':10} {'START':^27} {'STOP':^27} {'Nucleotide':^27}")
print(f"{'':10} {'Sn':>8} {'Sp':>8} {'Fs':>8} {'Sn':>8} {'Sp':>8} {'Fs':>8} {'Sn':>8} {'Sp':>8} {'Fs':>8}")
table("ATG", asn1, asp1, afs1, asn2, asp2, afs2, nucSn, nucSp, nucFs)
table("ATG + TTG", xsn1, xsp1, xfs1, xsn2, xsp2, xfs2, XnucSn, XnucSp, XnucFs)
