package au.edu.uq.imb.memesuite;

import java.io.File;

/**
 * This class describes a sequence file as a data source
 */
public class SequenceDataSource extends NamedFileDataSource {
  private Alphabet alphabet;
  private long count;
  private long total;
  private long min;
  private long max;
  private double mean;
  private double stdev;

  /**
   * Create a sequence data source from a file, the name of the file that the
   * submitter used and some basic information about the sequences in the file.
   */
  public SequenceDataSource(File file, String name, String defaultName,
      SequenceStat stats) {
    super(file, name, defaultName);
    this.alphabet = stats.guessAlphabet();
    this.count = stats.getCount();
    this.total = stats.getTotal();
    this.min = stats.getMin();
    this.max = stats.getMax();
    this.mean = stats.getAverage();
    this.stdev = stats.getStandardDeviation();
  }

  /**
   * Return the alphabet used by the sequences in the file.
   * @return The alphabet used by the sequences
   */
  public Alphabet getAlphabet() {
    return this.alphabet;
  }

  /**
   * Return the number of sequences in the file.
   * @return The number of sequences
   */
  public long getCount() {
    return this.count;
  }

  /**
   * Return the total number of bases (nucleotides or peptides) in the file.
   * @return The total number of bases
   */
  public long getTotal() {
    return this.total;
  }

  /**
   * Return the length of the shortest sequence in the file.
   * @return The length of the shortest sequence
   */
  public long getMin() {
    return this.min;
  }

  /**
   * Return the length of the longest sequence in the file.
   * @return The length of the longest sequence
   */
  public long getMax() {
    return this.max;
  }

  /**
   * Return the average sequence length
   * @return The average sequence length
   */
  public double getAverage() {
    return this.mean;
  }

  /**
   * Return the standard deviation from the average length
   * @return The standard deviation from the average length
   */
  public double getStandardDeviation() {
    return this.stdev;
  }
}
