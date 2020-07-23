package au.edu.uq.imb.memesuite.db;

import au.edu.uq.imb.memesuite.data.AlphStd;
import org.sqlite.SQLiteDataSource;

import java.io.*;
import java.util.ArrayList;
import java.util.EnumSet;
import java.util.List;
import java.util.logging.Level;
import java.util.logging.Logger;
import java.util.regex.*;
import java.sql.*;

import static au.edu.uq.imb.memesuite.db.SQL.*;

public class IndexedGenomeDBList extends DBList {

  private static Logger logger = Logger.getLogger("au.edu.uq.imb.memesuite.bedindexedgenomedb");

  public IndexedGenomeDBList(SQLiteDataSource ds) {
    super(ds);
  }

  protected PreparedStatement prepareListingsQuery(Connection conn, long id) throws SQLException {
    PreparedStatement ps = conn.prepareStatement(SELECT_INDEXED_GENOMES_LISTING);
    ps.setLong(1, id);
    return ps;
  }

  public IndexedGenomeDB getIndexedGenomeListing(long id) throws SQLException {
    IndexedGenomeDB genomeDB;
    Connection conn = null;
    PreparedStatement stmt = null;
    ResultSet rset = null;
    try {
      // create a database connection
      int i = 1;
      conn = ds.getConnection();
      stmt = conn.prepareStatement(SELECT_INDEXED_GENOMES_LISTING);
      stmt.setLong(1, id);
      rset = stmt.executeQuery();
      if (!rset.next()) throw new SQLException("No listing by that ID");
      String name = rset.getString(i++);
      String description = rset.getString(i++);
      String genome_release = rset.getString(i++);
      rset.close(); rset = null;
      stmt.close(); stmt = null;
      conn.close(); conn = null;
      genomeDB = new IndexedGenomeDB(id, name, description, genome_release);
    } finally {
      if (rset != null) {
        try {
          rset.close();
        } catch (SQLException e) { /* ignore */ }
      }
      if (stmt != null) {
        try {
          stmt.close();
        } catch (SQLException e) { /* ignore */ }
      }
      if (conn != null) {
        try {
          conn.close();
        } catch (SQLException e) {
          logger.log(Level.SEVERE, "Cleanup (after error) failed to close the DB connection", e);
        }
      }
    }
    return genomeDB;
  } // getIndexedGenomeListing

} // class IndexedGenomeDBList
