package au.edu.uq.imb.memesuite.db;

import au.edu.uq.imb.memesuite.data.Alphabet;

import java.io.File;
import java.sql.Connection;
import java.sql.PreparedStatement;
import java.sql.ResultSet;
import java.sql.SQLException;
import java.util.ArrayList;
import java.util.EnumSet;
import java.util.List;
import java.util.logging.Level;
import java.util.logging.Logger;

import static au.edu.uq.imb.memesuite.db.SQL.*;

/**
 * TODO input description
 */
public class SequenceDBList extends DBList {
  private static Logger logger = Logger.getLogger("au.edu.uq.imb.memesuite.web");

  public SequenceDBList(File db) throws ClassNotFoundException {
    super(db);
  }

  @Override
  protected ResultSet queryCategories(Connection connection) throws SQLException {
    PreparedStatement ps = connection.prepareStatement(SQL.SELECT_SORTED_CATEGORIES);
    return ps.executeQuery();
  }

  @Override
  protected ResultSet queryListings(Connection conn, long categoryId,
      int allowedAlphabets, boolean shortOnly) throws SQLException {
    PreparedStatement ps = conn.prepareStatement(SELECT_SEQUENCE_LISTINGS_OF_CATEGORY);
    ps.setLong(1, categoryId);
    ps.setInt(2, allowedAlphabets);
    ps.setBoolean(3, shortOnly);
    return ps.executeQuery();
  }

  public SequenceVersionView getVersions(long listingId) {
    return new SequenceVersionView(listingId, false, EnumSet.allOf(Alphabet.class));
  }

  public SequenceVersionView getVersions(long listingId, boolean shortOnly,
      EnumSet<Alphabet> allowedAlphabets) {
    return new SequenceVersionView(listingId, shortOnly, allowedAlphabets);
  }

  public SequenceFile getSequenceFile(long listingId, long edition, Alphabet alphabet)
      throws SQLException {
    Connection conn = null;
    PreparedStatement pstmt = null;
    ResultSet rset = null;
    SequenceFile sequenceFile = null;
    try {
      conn = ds.getConnection();
      pstmt = conn.prepareStatement(SELECT_SEQUENCE_FILE_OF_LISTING);
      pstmt.setLong(1, listingId);
      pstmt.setLong(2, edition);
      pstmt.setInt(3, alphabet.toInt());
      rset = pstmt.executeQuery();
      if (rset.next()) {
        long sequenceId = rset.getLong(1);
        String version = rset.getString(2);
        String description = rset.getString(3);
        String fileSeq = rset.getString(4);
        String fileBg = rset.getString(5);
        long sequenceCount = rset.getLong(6);
        long totalLen = rset.getLong(7);
        long minLen = rset.getLong(8);
        long maxLen = rset.getLong(9);
        double avgLen = rset.getDouble(10);
        double stdDLen = rset.getDouble(11);
        sequenceFile = new SequenceFile(sequenceId, alphabet, edition, version,
            description, fileSeq, fileBg, sequenceCount, totalLen,
            minLen, maxLen, avgLen, stdDLen);
      }
      rset.close();
      rset = null;
      pstmt.close();
      pstmt = null;
      conn.close();
      conn = null;
    } finally {
      if (rset != null) {
        try {
          rset.close();
        } catch (SQLException e) { /* ignore */ }
      }
      if (pstmt != null) {
        try {
          pstmt.close();
        } catch (SQLException e) { /* ignore */ }
      }
      if (conn != null) {
        try {
          conn.close();
        } catch (SQLException e) { /* ignore */ }
      }
    }
    return sequenceFile;
  }

  public class SequenceVersionView implements View<SequenceVersion> {
    private long listingId;
    private boolean shortOnly;
    private EnumSet<Alphabet> allowedAlphabets;
    protected Connection conn;
    protected ResultSet rset;
    protected SequenceVersion storage;
    protected SQLException firstError;

    public SequenceVersionView(long listingId, boolean shortOnly,
        EnumSet<Alphabet> allowedAlphabets) {
      this.listingId = listingId;
      this.shortOnly = shortOnly;
      this.allowedAlphabets = allowedAlphabets;
      conn = null;
      rset = null;
      storage = null;
      firstError = null;
      connect();
    }

    private ResultSet query() throws SQLException {
      PreparedStatement ps;
      ps = conn.prepareStatement(SELECT_SEQUENCE_FILES_OF_LISTING);
      ps.setLong(1, listingId);
      ps.setInt(2, SQL.enumsToInt(allowedAlphabets));
      ps.setBoolean(3, shortOnly);

      return ps.executeQuery();
    }

    private SequenceFile loadSequenceFile() throws SQLException {
      long id = rset.getLong(1);
      Alphabet alphabet = Alphabet.fromInt(rset.getInt(2));
      long edition = rset.getLong(3);
      String version = rset.getString(4);
      String description = rset.getString(5);
      String fileSeq = rset.getString(6);
      String fileBg = rset.getString(7);
      long sequenceCount = rset.getLong(8);
      long totalLen = rset.getLong(9);
      long minLen = rset.getLong(10);
      long maxLen = rset.getLong(11);
      double avgLen = rset.getDouble(12);
      double stdDLen = rset.getDouble(13);
      return new SequenceFile(id, alphabet, edition, version, description,
          fileSeq, fileBg, sequenceCount, totalLen, minLen, maxLen, avgLen,
          stdDLen);
    }

    private SequenceVersion loadNext() throws SQLException {
      boolean hasRow;
      long edition;
      String version;
      SequenceFile sequenceFile = loadSequenceFile();
      edition = sequenceFile.getEdition();
      version = sequenceFile.getVersion();
      List<SequenceFile> files = new ArrayList<SequenceFile>(3);
      files.add(sequenceFile);
      while ((hasRow = rset.next())) {
        sequenceFile = loadSequenceFile();
        if (sequenceFile.getEdition() != edition) break;
        files.add(sequenceFile);
      }
      if (!hasRow) {
        close();
      }
      return new SequenceVersion(edition, version, files);
    }

    private void connect() {
      boolean error = true;
      try {
        conn = ds.getConnection();
        rset = query();
        if (!rset.next()) return;
        storage = loadNext();
        error = false;
      } catch (SQLException e) {
        logger.log(Level.WARNING, "Problem accessing db", e);
        if (firstError == null) firstError = e;
      } finally {
        if (error) close();
      }
    }

    @Override
    public void close() {
      if (rset != null) {
        try {
          rset.close();
        } catch (SQLException e) {
          logger.log(Level.WARNING, "Problem closing result set", e);
          if (firstError == null) firstError = e;
        }
        rset = null;
      }
      if (conn != null) {
        try {
          conn.close();
          conn = null;
        } catch (SQLException e) {
          logger.log(Level.WARNING, "Problem closing connection to db", e);
          if (firstError == null) firstError = e;
        }
        conn = null;
      }
    }

    @Override
    public boolean hasError() {
      return (firstError == null);
    }

    @Override
    public SQLException getError() {
      return firstError;
    }

    @Override
    public boolean hasNext() {
      return (storage != null);
    }

    @Override
    public SequenceVersion next() {
      if (storage == null) return null;
      SequenceVersion value = storage;
      storage = null;
      if (rset != null) {
        try {
          storage = loadNext();
        } catch (SQLException e) {
          logger.log(Level.WARNING, "Problem retrieving next item from db", e);
          if (firstError == null) firstError = e;
          close();
        }
      }
      return value;  // generated code
    }

    @Override
    public void remove() {
      throw new UnsupportedOperationException("Remove is not supported");
    }
  }
}
