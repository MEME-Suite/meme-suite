package au.edu.uq.imb.memesuite.db;

import org.sqlite.SQLiteDataSource;

import java.util.logging.Logger;

/**
 * TODO input description
 */
public abstract class SequenceUpdater implements Runnable {
  protected SQLiteDataSource dataSource;
  private static Logger logger = Logger.getLogger("au.edu.uq.imb.memesuite.updatedb.updater");

  public SequenceUpdater(SQLiteDataSource dataSource) {
    this.dataSource = dataSource;
  }

}
