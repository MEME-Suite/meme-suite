package au.edu.uq.imb.memesuite;

/**
 * Calculate mean and standard deviation without storing values.
 * Uses recurrence formulas
 * M_k = M_{k-1} + (x_k - M_{k-1}) / k
 * S_k = S_{k-1} + (x_k - M_{k-1}) * (x_k - M_k)
 * Based on C++ implementation at http://www.johndcook.com/standard_deviation.html
 */
public class RunningStat {
  private long count;
  private double mean;
  private double oldMean;
  private double oldS;
  private double newS;

  public RunningStat() {
    this.count = 0;
    this.mean = 0;
  }

  /**
   * Update the calculation of mean and standard deviation with a new sample.
   * @param x The sample
   */
  public void update(double x) {
    this.count++;
    if (this.count == 1) {
      this.oldMean = x;
      this.mean = x;
      this.oldS = 0;
    } else {
      // update mean and variance calculation
      this.mean = this.oldMean + ((x - this.oldMean) / this.count);
      this.newS = this.oldS + ((x - this.oldMean) * (x - this.mean));
      //set up for next iteration
      this.oldMean = this.mean;
      this.oldS = this.newS;
    }
  }

  /**
   * Return the number of samples seen.
   * @return The number of samples
   */
  public long getCount() {
    return this.count;
  }

  /**
   * Returns the mean of all the samples seen or 0 when none have been seen.
   * @return The meadian of all samples
   */
  public double getMean() {
    return this.mean;
  }

  /**
   * Returns the variance of all the samples seen or 0 when less than 2 samples
   * have been seen.
   * @return The variance of all samples
   */
  public double getVariance() {
    return (this.count > 1) ? (this.newS / (this.count - 1)) : 0;
  }

  /**
   * Returns the standard deviation of all the samples seen or 0 when less than
   * 2 samples have been seen.
   * @return The standard deviation of all samples
   */
  public double getStandardDeviation() {
    return Math.sqrt(this.getVariance());
  }
}
