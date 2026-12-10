#assuming all coding strands

'''IMPROVEMENT REQUIRED'''

class Sequence:
    VALID_LETTERS = frozenset()

    def __init__(self, seq: str, seq_id: str): # <seq: str>: an input type hint seq that expects only str arg. seq_id gives a default empty str in case none given
        self.seq = seq.upper()
        self.seq_id = seq_id
        self._validate_seq()

    def _validate_seq(self):
        '''raises error when seq is empty or contains invalid characters (including newlines, spaces, tabs)'''
        if self.seq == "" or any(character not in self.VALID_LETTERS for character in self.seq):
            raise ValueError(f"{self.seq_id} contains (an) invalid character(s). Only {list(self.VALID_LETTERS)} are allowed. No spaces or newlines are allowed either.")

    def __len__(self) -> int:   #indicates an output type hint to be an int
        return len(self.seq)
    
    def find_motif(self, motif: str):
        '''find exact motif matches in seq and return the indices'''
        pass

class NucleicAcidSequence(Sequence):
    COMPLEMENT = {}

    def reverse_complement(self):    
        '''takes seq and returns its reverse complement as another NucleicAcidSequence obj'''
        revcom_seq = []
        for nt in self.seq:
            revcom_seq.insert(0, self.COMPLEMENT[nt])
        revcom_seq = "".join(revcom_seq)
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

        #warns when RNA seq length isn't a multiple of 3
        leftover_nt = len(self.seq) % 3
        if leftover_nt != 0:
            print(f"The last {leftover_nt} nucleotide(s) cannot be translated (incomplete codon)")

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

class SequenceCollection:
    '''reads, stores and process a collection of FASTA file.
    Functions: sort, count, filter, ID lookup'''
    TYPES = {"DNA": DNASequence, "RNA": RNASequence, "PROTEIN": ProteinSequence}    #mapping each seq_type to its corresponding Sequence class
    
    def __init__(self, path: str, seq_type=""):
        self.path = path
        self.seq_type =  seq_type.upper()
        if self.seq_type not in self.TYPES:
            raise ValueError("Expected a second argument: sequence type. Please input any of the valid sequence types: DNA, RNA, or PROTEIN")
        self.collection = self._from_fasta()
        self.id_list = self._list_id()

    def __len__(self) -> int:
        return len(self.collection)

    def _from_fasta(self):
        '''reads a collection of FASTA and returns a list of Sequence objects (the collection)'''
        seq_collection = []

        with open(self.path) as file:
            seq = []
            seq_id = None
            iterator = iter(file)   # creates an iterator to track the lines
            current_line = next(iterator, None)

            while current_line is not None:
                next_line = next(iterator, None)
                line = current_line.rstrip("\n")

                if line.startswith(">"):
                    if seq and seq_id:  
                        #if it's not the first line, stores the current seq_id and seq before moving on to the new line
                        seq = "".join(seq)
                        seq_collection.append(self.TYPES[self.seq_type](seq, seq_id))
                        #reset seq and seq_id for the new line
                        seq_id = str(line[1:]).partition(" ")[0]
                        seq = []
                    else:
                        #if it's the first line, saves the first seq_id
                        seq_id = str(line[1:]).partition(" ")[0]
                elif line == "":  
                    if next_line is None:
                        seq = "".join(seq)
                        seq_collection.append(self.TYPES[self.seq_type](seq, seq_id))  
                else:
                    seq.append(line)
                    if next_line is None:
                        seq = "".join(seq)
                        seq_collection.append(self.TYPES[self.seq_type](seq, seq_id))
                current_line = next_line
        return seq_collection

    def to_fasta(seq_collection, path: str, width: int=None):  #width: how many seq letters per line
        '''takes the collection and returns a fasta file
        I want the function to write outputs from filters, get_sequence etc'''
        with open(path, "w") as f:
            for record in seq_collection:
                f.write(f">{record.seq_id}\n")
                #separating the seq into chunks of length width
                chunks = [record.seq[i:i+width] for i in range(0, len(record), width)]
                f.write("\n".join(chunks) + "\n")

    def _list_id(self):
        seq_ids = []
        for record in self.collection:
            seq_ids.append(record.seq_id)
        return seq_ids

    def filter_gc(self, gc_min: float=None, gc_max: float=None):
        '''filters the collection based on qc_content.
        returns another list of sequences that pass the filter'''
        filtered_seq = []
        if gc_min == None and gc_max == None:
            raise ValueError("No filter parameters passed")    

        for seq in self.collection:
            gc = seq.gc_content()
            if gc_max == None and gc >= gc_min:
                filtered_seq.append(seq)
            elif gc_min == None and gc <= gc_max:
                filtered_seq.append(seq)
            elif gc_min and gc_max and gc <= gc_max and gc_min <= gc:
                filtered_seq.append(seq)
        return filtered_seq

    def filter_length(self, len_min: int=None, len_max=None):
        '''filters the collection based on len.
        returns another list of sequences that pass the filter'''
        filtered_seq = []
        if len_min == None and len_max == None:
            raise ValueError("No filter parameters passed")    

        for seq in self.collection:
            length = len(seq)
            if len_max == None and length >= len_min:
                filtered_seq.append(seq)
            elif len_min == None and length <= len_max:
                filtered_seq.append(seq)
            elif len_min and len_max and length <= len_max and len_min <= length:
                filtered_seq.append(seq)
        return filtered_seq

    def get_sequence(self, seq_id: str):
        '''returns the sequence object for a specific seq_id'''
        if seq_id in self.id_list:
            ind = self.id_list.index(seq_id)
            return self.collection[ind]
        else:
            print(f"{seq_id} is not found in the collection")

'''#----------------------------#----------------------------#----------------------------
#TESTING SequenceCollection.from_fasta(
collection = SequenceCollection("/Users/annisaaksa/practice_oop/rosalind_cons_1.txt", "dna")

filtered = collection.filter_length(100, 970)
SequenceCollection.to_fasta(filtered, "/Users/annisaaksa/practice_oop/rosalind_cons_2.txt", 60)'''