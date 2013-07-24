package au.edu.uq.imb.memesuite.db;

import java.io.File;

/**
 * TODO input description
 */
public interface FtpSource {
  public String getRemoteHost();
  public String getRemoteDir();
  public String getRemoteName();
  public long getRemoteSize();
  public String getRemotePath();
  public String getRemoteUrl();
  public String getLocalName();
  public void setSourceFile(File file);
}
