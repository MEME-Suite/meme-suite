package au.edu.uq.imb.memesuite;

import java.io.File;
import javax.activation.FileDataSource;

/**
 * Allows specifing an alternate name for a FileDataSource.
 * This can be helpful if the actual file name is just auto-generated
 * to avoid collisions.
 */
public class NamedFileDataSource extends FileDataSource {
  protected String realSourceName;
  protected String safeName;

  public NamedFileDataSource(File file, String realSourceName, String defaultName) {
    super(file);
    this.realSourceName = realSourceName;
    this.safeName = sanitizeName(realSourceName, defaultName);
  }

  public NamedFileDataSource(String name, String realSourceName, String defaultName) {
    super(name);
    this.realSourceName = realSourceName;
    this.safeName = sanitizeName(realSourceName, defaultName);
  }

  /**
   * Removes parts of a file name that may not be safe to use in the
   * file-system or shell.
   * @param name The file name to sanitize 
   * @param defaultName The file name to use when the original is null or
   * nothing is left after sanitizing.
   */
  protected static String sanitizeName(String name, String defaultName) {
    if (name == null) return defaultName;
    // convert spaces to underscores
    String safeName = name.replaceAll("\\s", "_");
    // remove 
    safeName = safeName.replaceAll("[^a-zA-Z0-9_,\\.\\-]", "");
    if (safeName.length() < 2) safeName = defaultName;
    return safeName;
  }

  @Override
  public String getName() {
    return this.safeName;
  }

  /**
   * gets the true un-sanitized source name.
   * @return The real source name
   */
  public String getRealSourceName() {
    return this.realSourceName;
  }
}
