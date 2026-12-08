#assuming all coding strands
class Sequence:
    VALID_LETTERS = frozenset()

    def __init__(self, seq: str, seq_id: str = ""): # <seq: str>: an input type hint seq that expects only str arg. seq_id gives a default empty str in case none given
        self.seq = seq.upper()
        self.seq_id = seq_id
        self._validate_seq()

    def _validate_seq(self):
        if self.seq == "" or any(character not in self.VALID_LETTERS for character in self.seq):
            raise ValueError(f"{self.seq_id} contains (an) invalid character(s). Only {list(self.VALID_LETTERS)} are allowed. No spaces or newlines are allowed either.")

    def __len__(self) -> int:   #indicates an output type hint to be an int
        return len(self.seq)
    
    def find_motif(self, motif: str): #return list of index?
        pass

class NucleicAcidSequence(Sequence):
    COMPLEMENT = {}

    def reverse_complement(self):    
        revcom_seq = ""
        for nt in self.seq:
            revcom_seq = self.COMPLEMENT[nt] + revcom_seq
        return type(self)(revcom_seq, f"{self.seq_id}_rc")  #returning another NucleicAcidSequence obj
   
    def gc_content(self) -> float:
        gc_count = self.seq.count("G") + self.seq.count("C")
        return gc_count / len(self)
    
class ProteinSequence(Sequence):
    VALID_LETTERS = frozenset("ACDEFGHIKLMNPQRSTVWY")  #still only the 20 aa and the * stop
 
class RNASequence(NucleicAcidSequence):
    VALID_LETTERS = frozenset("ACGU")   #for the strict ver, only allow ACGU. Expand with R/Y/N later)
    COMPLEMENT = {'A':'U', 'U':'A', 'G':'C', 'C':'G'}
    CODON_TABLE = {'UUU':'F', 'CUU':'L', 'AUU':'I', 'GUU':'V', 'UUC':'F', 'CUC':'L', 'AUC':'I', 'GUC':'V', 
                   'UUA':'L', 'CUA':'L', 'AUA':'I', 'GUA':'V', 'UUG':'L', 'CUG':'L', 'AUG':'M', 'GUG':'V', 
                   'UCU':'S', 'CCU':'P', 'ACU':'T', 'GCU':'A', 'UCC':'S', 'CCC':'P', 'ACC':'T', 'GCC':'A', 
                   'UCA':'S', 'CCA':'P', 'ACA':'T', 'GCA':'A', 'UCG':'S', 'CCG':'P', 'ACG':'T', 'GCG':'A', 
                   'UAU':'Y', 'CAU':'H', 'AAU':'N', 'GAU':'D', 'UAC':'Y', 'CAC':'H', 'AAC':'N', 'GAC':'D', 
                   'CAA':'Q', 'AAA':'K', 'GAA':'E', 'CAG':'Q', 'AAG':'K', 'GAG':'E', 'UGU':'C', 'CGU':'R', 
                   'AGU':'S', 'GGU':'G', 'UGC':'C', 'CGC':'R', 'AGC':'S', 'GGC':'G', 'CGA':'R', 'AGA':'R', 
                   'GGA':'G', 'UGG':'W', 'CGG':'R', 'AGG':'R', 'GGG':'G'}
    STOP_CODONS = frozenset(["UAA", "UAG", "UGA"])

    def translate(self) -> ProteinSequence:
        '''translates RNA into protein starting from the beginning to end until it finds a stop codon or runs
        out of sequence'''

        start_index = 0
        protein_seq = ""
        while start_index < len(self):
            codon = self.seq[start_index: start_index+3]
            if len(codon) < 3 or codon in self.STOP_CODONS:  #add warning when len(codon)<3 later
                break
            protein_seq = protein_seq + self.CODON_TABLE[codon]
            start_index += 3
        return ProteinSequence(protein_seq, f"{self.seq_id}_prot")

class DNASequence(NucleicAcidSequence):
    VALID_LETTERS = frozenset("ACGT")   #for the strict ver, only allow ACGT. Expand with R/Y/N later)
    COMPLEMENT = {'A':'T', 'T':'A', 'G':'C', 'C':'G'}
    #so far, the attributes are the same as the general Sequence so there is no need to define anything new here
    
    def transcribe(self) -> RNASequence:
        rna_seq = self.seq.replace("T", "U")
        return RNASequence(rna_seq, f"{self.seq_id}_rna")

class SequenceCollection(): #process raw FASTA file and return sequences that can be processed through the above classes
    #methods:
        #reads a FASTA file containing one or multiple sequences and put the sequence(s) into a collection
        #writes back into a new FASTA
        #filters
        #sort
        #summaries, comparing all sequences in the FASTA input file
    pass

#----------------------------#----------------------------#----------------------------
#TESTING
my_seq = DNASequence("ACGATGGGGTCCGACTATAAC", "seq_1")
print(my_seq.seq)
print(my_seq.gc_content())
print(my_seq.reverse_complement().seq)
print(my_seq.transcribe().seq)
print(my_seq.transcribe().translate().seq)