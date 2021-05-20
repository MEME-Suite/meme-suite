package au.edu.uq.imb.memesuite.data;

import au.edu.uq.imb.memesuite.util.JsonWr;
import au.edu.uq.imb.memesuite.util.SampleStats;

import java.io.IOException;
import java.util.Arrays;
import java.util.Collection;

/**
 * Calculate statistics on the loci
 */
public class LociStats extends SequenceStats implements SequenceInfo, LociInfo {
  private boolean frozen;
  private SampleStats stats;

  /**
   * Class constructor
   */
  public LociStats() {
    super();
  }

  /**
   * Return the total count of loci
   * @return The total count of loci
   */
  public long getLociCount() {
    //return this.stats.getCount();
    return 0;
  }

  @Override
  public void outputJson(JsonWr out) throws IOException {
    out.startObject();
    out.property("type", "loci");
    out.property("count", getLociCount());
    out.property("alphabet", guessAlphabet().name());
    out.property("count", getSequenceCount());
    out.property("min", getMinLength());
    out.property("max", getMaxLength());
    out.property("avg", getAverageLength());
    out.property("total", getTotalLength());
    out.endObject();
  }
}
