package au.edu.uq.imb.memesuite.data;

import au.edu.uq.imb.memesuite.util.FileCoord;

import java.io.File;
import javax.activation.FileDataSource;

/**
 * Allows specifing an alternate name for a FileDataSource.
 * This can be helpful if the actual file name is just auto-generated
 * to avoid collisions.
 */
public class NamedFileDataSource extends FileDataSource {
  protected FileCoord.Name name;

  public NamedFileDataSource(File file, FileCoord.Name name) {
    super(file);
    this.name = name;
  }

  public NamedFileDataSource(String file, FileCoord.Name name) {
    super(file);
    this.name = name;
  }

  @Override
  public String getName() {
    return this.name.getSafeName();
  }

  /**
   * gets the true un-sanitized source name.
   * @return The real source name
   */
  public String getOriginalName() {
    return this.name.getOriginalName();
  }
}
