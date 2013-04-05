package au.edu.uq.imb.memesuite;

/**
 * Calculate statistics on the sequences
 */
public class SequenceStat {
  private RunningStat runningStat;
  private long min;
  private long max;
  private long total;
  private long seqLength;
  private long[] lnum;

  /**
   * Class constructor
   */
  public SequenceStat() {
    this.runningStat = new RunningStat();
    this.min = 0;
    this.max = 0;
    this.total = 0;
    this.seqLength = 0;
    this.lnum = new long[27];
  }

  /**
   * Process the sequence and update the statistics
   * @param sequence the complete sequence
   * @see #addSeqPart(CharSequence)
   * @see #endSeq()
   */
  public void addSeq(CharSequence sequence) {
    this.addSeqPart(sequence);
    this.endSeq();
  }

  /**
   * Process the sequence and update the statistics
   * @param buffer a character buffer containing the complete sequence
   * @param start the start index of the sequence in the buffer
   * @param length the length of the sequence in the buffer
   * @see #addSeqPart(char[], int, int)
   * @see #endSeq()
   */
  public void addSeq(char[] buffer, int start, int length) {
    this.addSeqPart(buffer, start, length);
    this.endSeq();
  }

  /**
   * Add part of a sequence to be processed.
   * When the full sequence has been process with this method endSeq should be called.
   * @param sequencePart The characters that comprise part of a sequence
   * @see #endSeq()
   */
  public void addSeqPart(CharSequence sequencePart) {
    this.seqLength += sequencePart.length();
    for (int i = 0; i < sequencePart.length(); i++) {
      char l = sequencePart.charAt(i);
      if (l >= 'A' && l <= 'Z') {
        this.lnum[l - 'A']++;
      } else if (l >= 'a' && l <= 'z') {
        this.lnum[l - 'a']++;
      } else {
        this.lnum[26]++;
      }
    }
  }

  /**
   * Add part of a sequence to be processed.
   * When the full sequence has been process with this method endSeq should be called.
   * @param buffer a character buffer containing part of a sequence
   * @param start the start index of the part of the sequence in the character buffer
   * @param length the length of the sequence part in the buffer
   * @see #endSeq()
   */
  public void addSeqPart(char[] buffer, int start, int length) {
    this.seqLength += length;
    int end = start + length;
    for (int i = start; i < end; i++) {
      char l = buffer[i];
      if (l >= 'A' && l <= 'Z') {
        this.lnum[l - 'A']++;
      } else if (l >= 'a' && l <= 'z') {
        this.lnum[l - 'a']++;
      } else {
        this.lnum[26]++;
      }
    }
  }

  /**
   * Complete processing of a sequence and update the stastics to include the sequence.
   */
  public void endSeq() {
    this.runningStat.update(this.seqLength);
    if (this.total == 0) {
      this.min = this.seqLength;
      this.max = this.seqLength;
    } else {
      if (this.min > this.seqLength) this.min = this.seqLength;
      if (this.max < this.seqLength) this.max = this.seqLength;
    }
    this.total += this.seqLength;
    this.seqLength = 0;
  }

  /**
   * Return the total count of sequences
   * @return The total count of sequences
   */
  public long getCount() {
    return this.runningStat.getCount();
  }

  /**
   * Return the total length of the sequence data
   * @return The total length of the sequence data
   */
  public long getTotal() {
    return this.total;
  }

  /**
   * Return the length of the smallest sequence seen or 0 when none have been seen.
   * @return The length of the smallest sequence
   */
  public long getMin() {
    return this.min;
  }

  /**
   * Return the length of the largest sequence seen or 0 when none have been seen.
   * @return The length of the largest sequence
   */
  public long getMax() {
    return this.max;
  }

  /**
   * Returns the average of all the sequence lengths seen or 0 when none have
   * been seen.
   * @return The average sequence length
   */
  public double getAverage() {
    return this.runningStat.getMean();
  }

  /**
   * Returns the standard deviation of all the sequence lengths seen or 0 when
   * less than 2 sequence lengths have been seen.
   * @return The standard deviation of all sequence lengths
   */
  public double getStandardDeviation() {
    return this.runningStat.getStandardDeviation();
  }

  /**
   * Try to guess the alphabet of the sequences by looking at the character frequencies.
   *
   * @return The most likely alphabet of the sequences
   */
  public Alphabet guessAlphabet() {
    return Alphabet.guess(this.lnum);
  }
}
