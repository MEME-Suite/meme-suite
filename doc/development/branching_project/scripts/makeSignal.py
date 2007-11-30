#!/usr/bin/env python

import random
import sequence
import sys
import string
import operator

dna_char = "ACGT"
dna_comp = {"A":"T", "C":"G", "G":"C", "T":"A"}
strands = " +-"

class Signal:
  # A signal is a DNA sequence of width w. Positions within a signal may
  # contain up to d mutations. The signal may be inserted into a sequence
  # at a particular site, where the site references the sequence number
  # the signal is located within, the position (offset) of the signal relative 
  # to the beginning of the sequence and the strand the signal is on. 

  def __init__(self, signal, num_mutations, strand=None, site=None):
    self.signal = signal
    self.mutations = num_mutations
    self.strand = strand
    self.site = site

  def getSignal(self):
    return self.signal

  def getNumMutations(self):
    return self.mutations

  def getStrand(self):
    return self.strand

  def getSignalSite(self):
    return self.site

  def setSignalSite(self, site):
    self.site = site

def makeSeq(l):
  # inputs:
  #  l		length of sequence to be generated
  #
  # Randomly creates a sequence of length l
  seq = ""  # initialize the random number generator
  for i in range(0, l):
    seq += dna_char[random.randint(0, 3)]
  return seq

def makeSignals(signal, n, max_d, min_d=0, revcomp=0, direction=None):
  # inputs:
  #  signal     the consensus signal (string)
  #  n		number of signals required
  #  max_d      maximum number of mutations within a signal
  #  min_d      minimum number of mutations within a signal
  #  revcomp    0 if signals on positive strand only
  #             1 if signals on positive and negative strands
  #  direction	an array containing the strand allocation for the signals
  #		(where '+' refers to the positive strand and '-' refers 
  #		to the negative strand)
  #
  # Returns an array of n signals containing a maximum of max_d mutations
  # and a minimum of min_d mutations. The direction of the signal is
  # determined by the corresponding array value in the direction array.
  # Only one mutation per signal position is permitted.
  
  # create n signals to be mutated
  signals = n*[signal]

  w = len(signal) # the width of the signal

  # check that the maximum number of mutations is valid
  if (w < max_d):
    print >> sys.stderr, "Invalid number of mutations in makeSignal", sys.exit(1)
  
  # create random mutations
  for i in range(n):
    signals[i] = list(signal)
    motif_positions = range(w)
    # randomly select the number of mutations
    num_mutations = random.randint(min_d, max_d)
    # select the positions to mutate
    for j in range(num_mutations):
      posn = random.choice(motif_positions)
      #print >> sys.stderr, "posn = " + str(posn)
      motif_positions.remove(posn)
      cand_letters = list(dna_char)	# copy alphabet to a string
      cand_letters.remove(signal[posn])	# remove actual letter 
      signals[i][posn] = random.choice(cand_letters)
      
    # check the strand
    if (direction != None):
      strand = direction[i]
      if (strand == '-'):
        signals[i] = getRevComp(signals[i])
    else:
      strand = ' '

    # add signal to a list (changing it from string to Signal object)
    signals[i] = string.join(signals[i], "")
    signals[i] = Signal(signals[i], num_mutations, strand)
  return signals

def insertSignal(signal, seq, offset=None, direction=None):
  # inputs:
  #  signals		an array of signal objects
  #  offsets		the offset where each signal is to be inserted
  #  seq_list		an array of sequence objects to insert the signals
  #  direction		an array of strand asignments for each sequence in seq_list
  #
  # Inserts a signal into each sequence in seq_list. Returns an array of sequence
  # objects containing the modified sequences

  # get sequence info
  name = seq.getName()
  seq_data = seq.getSeq()

  # select a random offset if none given
  if (offset == None):
    # insert signal in random position
    offset = random.randint(0,len(seq))

  # insert the signal in the appropriate strand
  if (direction == '-'):
    offset = len(seq) - offset

  # insert the signal
  signal_seq = seq_data[:offset]+str(signal)+seq_data[offset:]

  # create a modified sequence object to return
  new_seq = sequence.Seq(name, signal_seq)

  return new_seq


def getRevComp(seq):
  # returns the reverse complement of a sequence

  # check that input is a DNA sequence
  for letter in seq:
    if letter not in dna_char:
      print >> sys.stderr, "Input not a DNA sequence", sys.exit(1)

  revcomp = ""
  for letter in seq:
    revcomp += dna_comp[letter]
  revcomp = list(revcomp)
  revcomp.reverse()
  return  "".join(revcomp)

