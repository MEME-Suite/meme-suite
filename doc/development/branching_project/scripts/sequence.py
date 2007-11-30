#!/usr/local/lib/python

import string, sys

dnachar = "ACGT"
rnachar = "ACGU"
protchar = "ACDEFGHIKLMNPQRSTVWY"
sequenceTypes = {"dna":"DNA bases", "rna":"RNA bases", "prot":"amino acids"}	

class Seq:
	""" Simple biological sequence class.
	
	name: the sequence name, if any
	data: the sequence data as a string (input expects a list of strings)
	info: can contain additional sequence information apart from the name
	type: "dna", "rna", "prot" or None
	"""
	
	def __init__(self, name, sequence, seqinfo = "", seqtype = None):
		self.name = name
		self.info = seqinfo
		# note: may want to check and/or clean up the sequence?
		
		# make sequence upper case
		self.data = string.upper("".join(sequence))
		
		if seqtype:
			self.seqtype = seqtype
			
		else:  # very simple assignment of DNA and protein
			self.set_seq_type()

		return
			
	#basic data
	def getName(self):
		return self.name
	def getInfo(self):
		return self.info
	def getAlphabet(self):
		return self.alphabet
	def getType(self):
		""" Is it dna, rna or protein?"""
		if not self.seqtype:
			print >> sys.stderr,  "Sequence", self.getName(), "does not have a type assigned"
			return None
		else:
			return self.seqtype
	def units(self):
		""" bases or amino acids, depending on sequence type"""
		if not self.seqtype:
			return "characters"
		else:
			return sequenceTypes[self.seqtype] 

	def setName(self, name):
		self.name = name
	def setType(self, seqtype):
		if seqtype in sequenceTypes.keys():
			self.seqtype = seqtype
		else:
			print >> sys.stderr,  "This is not a known sequence type:", seqtype
			print >> sys.stderr,  "Choices are", sequenceTypes.keys()
			
	def nice(self):
		""" A hopefully useful short description of the sequence"""
		print self.getName(), ":", self.getLen(), self.units()
			
	#sequence functions	
	def getSeq(self):
		return self.data
		
	def getLen(self):
		return len(self.data)
		
	def getSite(self, position):
		""" Note that positions go from 0 to len-1"""
		return self.data[position]
		
	def set_seq_type(self):
		""" Simple assignment of DNA, RNA or Protein sequence type and alphabet
		"""
		
		# dna?
		for char in self.data:
			if char not in dnachar:
				break
		else:
			self.seqtype = "dna"
			self.alphabet = dnachar
			return

		# rna?
		for char in self.data:
			if char not in rnachar:
				break
		else:
			self.seqtype = "rna"
			self.alphabet = rnachar
			return
			
		# protein?
		for char in self.data:
			if char not in protchar:
				break
		else:
			self.seqtype = "prot"
			self.alphabet = protchar
			return
					
		self.seqtype = None


def readFastaFile(filename):
	""" Read one or more sequences from a file in Fasta format"""
	
	seqlist = []
	seqname = None
	seqinfo = None
	seqdata = []
	fh = open(filename)
	thisline = fh.readline()
	while (thisline):
		if (thisline[0] == '>'): # new sequence
			if (seqname):
				seqthing = Seq(seqname, seqdata, seqinfo)
				seqlist.append(seqthing)
			seqinfo = thisline[1:-1]
			seqname = seqinfo.split()[0] ##up to first space
			seqdata = [] 
		else:  # pull out the sequence data
			cleanline = thisline.split()
			seqdata.append("".join(cleanline))
			
		thisline = fh.readline()
		
	if (seqname):
		seqthing = Seq(seqname, seqdata, seqinfo)
		seqlist.append(seqthing)
		#print >> sys.stderr, "Read in",len(seqlist),"sequences from the file"
	else:
		print >> sys.stderr, "Sorry, no sequences in Fasta format found in this file"
		
	fh.close()
	return seqlist

def _writeOneFasta(sequence, filehandle):
	""" Write one sequence in fasta format to an already open file"""
	filehandle.write(">" + sequence.getName()+"\n")
	data = sequence.getSeq()
	lines = (sequence.getLen() -1) / 60 + 1
	for i in range(lines):
		#note: python lets us get the last line (var length) free
		lineofseq = data[i*60 : (i+1)*60] + "\n" 
		filehandle.write(lineofseq)
	
def writeFastaFile(sequence, filename):
	""" Write a list (or a single) of Seq to a file"""
	fh = open(filename, "w")
	if isinstance(sequence, Seq):
		_writeOneFasta(sequence, fh)
	else:
		for seq in sequence:
			if isinstance(seq, Seq):
				_writeOneFasta(seq, fh)
			else:
				print >> sys.stderr,  "Warning: could not write out nonsequence object:"
				print >> sys.stderr,  seq

	fh.flush()	
	fh.close()
