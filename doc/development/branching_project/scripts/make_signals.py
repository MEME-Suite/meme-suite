#!/usr/bin/env python2
# AUTHOR: Tom Whitington, adapted from Emma Redhead & Timothy Bailey
# CREATE DATE: 18 APR 2006

import random
import sequence
import sys
import string
import operator

dna_char = "ACGT"
dna_comp = {"A":"T", "C":"G", "G":"C", "T":"A"}
strands = " +-"

class Signal:
  # Updated on 18-03: The concept of a signal containing a number of
  # "mutations" is becoming less relevant. The motif is now defined by
  # two strings instead of one, in the case of VM2 signal generation.
  # The number of mutations is defined as the number of positions in the
  # signal instance that deviate from the sequence(s) defining the motif.
  # In the future, it may be necessary to redefine the Signal class; I could
  # have a base "Site" class, (ie rename "Signal" to "Site" for clarity), and
  # then perhaps have subclasses for sites generated using the different
  # approaches (FM, VM, VM2).

  # Updated on 27-03. Now, there can be 0 to w positions mutated in a given
  # signal, if makeSignalsVM (Variable number of Mutations) is used instead of
  # makeSignals.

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


def makeSignalsFM(signal, n, max_d, min_d=0, revcomp=0, direction=None):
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
    print >> sys.stderr, "Invalid number of mutations in makeSignal",
    sys.exit(1)
  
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
  #  direction		an array of strand asignments for each sequence in
  #                     seq_list
  #
  # Inserts a signal into each sequence in seq_list. Returns an array of
  # sequence objects containing the modified sequences

  # get sequence info
  name = seq.getName()
  seq_data = seq.getSeq()

  # select a random offset if none given
  if (offset == None):
    # insert signal in random position
    offset = random.randint(0,seq.getLen())

  # insert the signal in the appropriate strand
  if (direction == '-'):
    offset = seq.getLen() - offset

  # insert the signal
  signal_seq = seq_data[:offset]+str(signal)+seq_data[offset:]

  # Update the sequence name to include the info about the planted site:
  name = name + " " + str(offset) + "," + str(len(str(signal)))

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


def makeSignalsVM(signal, n, p, revcomp=0, direction=None):
  # inputs:
  #  signal     the consensus signal (string)
  #  n		number of signals required
  #  p          the probability of a given position originating from the
  #             signal, rather than any of the alternative nucleotides
  #  revcomp    0 if signals on positive strand only
  #             1 if signals on positive and negative strands
  #  direction	an array containing the strand allocation for the signals
  #		(where '+' refers to the positive strand and '-' refers 
  #		to the negative strand)
  #
  # Returns an array of n signals, each containing 0 to w mutations. Each
  # position in the signal is independently mutated with a probability (1-p),
  # so the number of mutations in the resulting signal will exhibit a binomial
  # distribution. The direction of the signal is determined by the
  # corresponding array value in the direction array.
  

  # TMP:
  #print >> sys.stderr, "p = " + str(p)

  # create n signals to be mutated
  signals = n*[signal]

  w = len(signal) # the width of the signal

  # Generate the n required signals, each containing 0 to w mutations:
  for i in range(n):
    signals[i] = list(signal)
    num_mutations = 0

    # Mutate each position in the signal with a probility p:
    for sig_idx in range(w):
      if (random.random() > p):
        cand_letters = list(dna_char)	     # copy alphabet to a string
        cand_letters.remove(signal[sig_idx]) # remove actual letter 
        signals[i][sig_idx] = random.choice(cand_letters)
        num_mutations = num_mutations + 1
      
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


def makeSignalsVM2(motif_seq1, motif_seq2, n, p, revcomp=0, direction=None):
  # inputs:
  #  motif_seq1  the first sequence describing part of the motif (string)
  #  motif_seq2  the second sequence, completing the motif description (string)
  #  n		 number of signals required
  #  p           the probability of a given position coming from the signal
  #              nucleotides (in motif_seq1 and motif_seq2), rather than any of
  #              the alternative nucleotides
  #  revcomp     0 if signals on positive strand only
  #              1 if signals on positive and negative strands
  #  direction	 an array containing the strand allocation for the signals
  #		 (where '+' refers to the positive strand and '-' refers 
  #		 to the negative strand)
  #
  # Returns an array of n signals. Each position "idx" in the signal will
  # contain a nucleotide according to the following probabilities:
  #   Pr(signal_seq1[idx]) = p/2
  #   Pr(signal_seq2[idx]) = p/2
  #   Pr(nucleotide 1 from the remaining two nucleotides) = 1/2 - p/2
  #   Pr(nucleotide 2 from the remaining two nucleotides) = 1/2 - p/2
  # The contents of each position is determined independently, using the
  # nucleotides signal_seq1[idx] and signal_seq2[idx].
  # The direction of the signal is determined by the corresponding array value
  # in the direction array.
  # create n signals to be mutated

  # Assert that motif_seq1 is the same length as motif_seq2:
  if (len(motif_seq1) != len(motif_seq2)):
    print >> sys.stderr, "ERROR: len(motif_seq1) != len(motif_seq2)"
    sys.exit(1)

  signals = n*[motif_seq1]

  w = len(motif_seq1) # the width of the signal

  # Generate the n required signals, using p and the two sequences describing
  # the motif:
  for i in range(n):
    # Generate an array to store the current (ith) signal:
    signals[i] = range(w)
    # "Mutations" are defined as positions whose nucleotides are NOT chosen
    # from the two sequences which describe the motif:
    num_mutations = 0

    # Generate each position of the signal:
    for sig_idx in range(w):
      # Motif sequence letter choices:
      if (random.random() < p):
        # The letter at the current position is taken from the two sequences
        # specifying the motif:
        motif_letters = [motif_seq1[sig_idx], motif_seq2[sig_idx]]
        signals[i][sig_idx] = random.choice(motif_letters)
      else:
        # The letter at the current position is taken from the complementary
        # set of nucleotides:
        cand_letters = list(dna_char)
        cand_letters.remove(motif_seq1[sig_idx])
        if (motif_seq1[sig_idx] != motif_seq2[sig_idx]):
          cand_letters.remove(motif_seq2[sig_idx])
        signals[i][sig_idx] = random.choice(cand_letters)
        num_mutations = num_mutations + 1
      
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
  
