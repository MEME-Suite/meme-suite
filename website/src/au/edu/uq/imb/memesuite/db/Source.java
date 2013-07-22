package au.edu.uq.imb.memesuite.db;

import au.edu.uq.imb.memesuite.data.Alphabet;
import au.edu.uq.imb.memesuite.data.SequenceInfo;

import java.io.File;

/**
 * TODO input description
 */
public interface Source extends SequenceInfo {
  public int getRetrieverId();
  public String getCategoryName();
  public String getListingName();
  public String getListingDescription();
  public Alphabet getSequenceAlphabet();
  public int getSequenceEdition();
  public String getSequenceVersion();
  public String getSequenceDescription();
  public String generateLocalName();
  public void setPackedFile(File file);
  public File getPackedFile();
  public void setSequenceFile(File file);
  public File getSequenceFile();
  public void setBgFile(File file);
  public File getBgFile();
  public void setStats(long count, long minLen, long maxLen, double avgLen, double stdDLen, long totalLen);
}
