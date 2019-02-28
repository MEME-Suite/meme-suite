package au.edu.uq.imb.memesuite.db;

import java.io.*;
import java.util.ArrayList;
import java.util.List;
import java.util.logging.Level;
import java.util.logging.Logger;
import java.util.regex.*;
import java.sql.*;

import org.sqlite.*;

public class CisMapperDBList extends DBList {
  private File tsv;

  private static Logger logger = Logger.getLogger("au.edu.uq.imb.memesuite.web");

  public CisMapperDBList(File tsv) throws ClassNotFoundException, IOException, SQLException {
    super(loadCisMapperTSV(tsv), true);
    this.tsv = tsv;
  }

  /**
   * Get the source file that the database was created from.
   * @return the TSV file that was loaded to create the database.
   */
  public File getTSV() {
    return tsv;
  }

  public CisMapperDB getCisMapperListing(long listingId) throws SQLException {
    CisMapperDB cismapperDB;
    Connection conn = null;
    PreparedStatement stmt = null;
    ResultSet rset = null;
    try {
      // create a database connection
      conn = ds.getConnection();
      stmt = conn.prepareStatement(SQL.SELECT_CISMAPPER_PRIMARY_OF_LISTING);
      stmt.setLong(1, listingId);
      rset = stmt.executeQuery();
      if (!rset.next()) throw new SQLException("No listing by that ID");
      String name = rset.getString(1);
      String description = rset.getString(2);
      String genome_release = rset.getString(3);
      String rna_source = rset.getString(4);
      String tissues = rset.getString(5);
      String histone_root = rset.getString(6);
      String histone_names = rset.getString(7);
      String max_link_distances = rset.getString(8);
      String expression_root = rset.getString(9);
      String expression_file_type = rset.getString(10);
      String anotation_file_name = rset.getString(11);
      String annotation_type = rset.getString(12);
      String transcript_types = rset.getString(13);
      int min_feature_count = rset.getInt(14);
      int min_max_expression = rset.getInt(15);
      rset.close(); rset = null;
      stmt.close(); stmt = null;
      conn.close(); conn = null;
      cismapperDB = new CisMapperDB( listingId, name, description, genome_release, 
	rna_source, tissues, histone_root, histone_names, max_link_distances, 
	expression_root, expression_file_type, annotation_file_name, 
	annotation_type, transcript_types, min_feature_count, min_max_expression
      );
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
    return cismapperDB;
  } // getCisMapperListing

  private static File loadCisMapperTSV(File tsv) throws ClassNotFoundException, IOException, SQLException {
    // load the JDBC needed
    Class.forName("org.sqlite.JDBC");
    // create the file to contain the database
    File db = File.createTempFile("cismapper_db_", ".sqlite");
    db.deleteOnExit();
    // configure the database
    SQLiteConfig config = new SQLiteConfig();
    config.enforceForeignKeys(true);
    SQLiteDataSource ds = new SQLiteDataSource(config);
    ds.setUrl("jdbc:sqlite:" + db);
    // open a connection
    Connection connection = null;
    try {
      connection = ds.getConnection();
      Statement statement = connection.createStatement();
      statement.executeUpdate(SQL.CREATE_TBL_CATEGORY);
      statement.executeUpdate(SQL.CREATE_TBL_LISTING);
      statement.executeUpdate(SQL.CREATE_TBL_CISMAPPER_PRIMARY);
      connection.setAutoCommit(false);
      importCisMapperTSV(tsv, connection);
      connection.commit();
    } finally {
      if (connection != null) {
        try {
          connection.close();
        } catch (SQLException e) { /* ignore */ }
      }
    }
    if (!db.setLastModified(tsv.lastModified())) {
      logger.log(Level.WARNING, "Failed to set last modified date on " + db);
    }
    logger.log(Level.INFO, "Loaded CISMAPPER TSV \"" + tsv + "\" into \"" + db + "\"");
    return db;
  } // loadCisMapperTSV

  private static void importCisMapperTSV(File tsv, Connection connection) throws IOException, SQLException {
    String line;
    Long categoryId = null;
    Pattern emptyLine = Pattern.compile("^\\s*$");
    Pattern commentLine = Pattern.compile("^#");
    BufferedReader in = null;
    try {
      // open the tsv file for reading
      in = new BufferedReader(new InputStreamReader(new FileInputStream(tsv), "UTF-8"));
      // create the prepared statements
      PreparedStatement pstmtCategory = connection.prepareStatement(
          SQL.INSERT_CATEGORY, Statement.RETURN_GENERATED_KEYS);
      PreparedStatement pstmtListing = connection.prepareStatement(
          SQL.INSERT_LISTING, Statement.RETURN_GENERATED_KEYS);
      PreparedStatement pstmtCisMapperPrimary = connection.prepareStatement(
          SQL.INSERT_CISMAPPER_PRIMARY, Statement.NO_GENERATED_KEYS);
      // now read the tsv file
      while ((line = in.readLine()) != null) {
        // skip any empty lines or comments
        if (emptyLine.matcher(line).find()) continue;
        if (commentLine.matcher(line).find()) continue;
        line = line.trim();
        // check we have enough items on the line to do something
        String[] values = line.split("\\s*\t\\s*");	// split on tab
        if (values.length < 15) {
          logger.log(Level.WARNING, "TSV line has " + values.length +
              " values but expected 15.");
          continue;
        }
        // check that a name was supplied
        if (emptyLine.matcher(values[0]).find()) {
          logger.log(Level.WARNING, "TSV line has no entry for name column.");
          continue;
        }
        // test to see if we have a category or a selectable listing
        if (emptyLine.matcher(values[0]).find()) {
          // category
          String name = values[0].trim();
          pstmtCategory.setString(1, name);
          pstmtCategory.executeUpdate();
          // now get the category Id
          ResultSet rs = pstmtCategory.getGeneratedKeys();
          if (!rs.next()) throw new SQLException("Failed to get Category Id.\n");
          categoryId = rs.getLong(1);
          rs.close();
          logger.log(Level.FINE, "Loaded CisMapper Category: " + name);
        } else {
          // listing
          if (values.length < 15) {
            logger.log(Level.WARNING, "TSV line has " + values.length +
                " values but expected 15 for a CISMAPPER listing.");
            continue;
          }
          String name = values[0];
          String description = values[1];
          int min_feature_count, min_max_expression;
          try {
            promStart = Integer.parseInt(values[13], 10);
            promStop = Integer.parseInt(values[14], 10);
          } catch (NumberFormatException e) {
            logger.log(Level.WARNING,
                "CISMAPPER listing doesn't have numbers for the min_feature_count or min_max_expression;");
            continue;
          }
          // check we have a category to store the listing under
          if (categoryId == null) {
            // create a dummy category with an empty name
            pstmtCategory.setString(1, "");
            pstmtCategory.executeUpdate();
            // now get the category Id
            ResultSet rs = pstmtCategory.getGeneratedKeys();
            if (!rs.next()) throw new SQLException("Failed to get Category Id.\n");
            categoryId = rs.getLong(1);
            rs.close();
          }
          // now create the listing
          pstmtListing.setLong(1, categoryId);
          pstmtListing.setString(2, name);
          pstmtListing.setString(3, description);
          pstmtListing.executeUpdate();
          ResultSet rs = pstmtListing.getGeneratedKeys();
          if (!rs.next()) throw new SQLException("Failed to get Listing Id.\n");
          long listingId = rs.getLong(1);
          rs.close();
          // create the CISMAPPER primary listing
          int i = 1; 
          pstmtCisMapperPrimary.setLong(i++, listingId);
          pstmtCisMapperPrimary.setString(i++, genome_release);
          pstmtCisMapperPrimary.setString(i++, rna_source);
          pstmtCisMapperPrimary.setString(i++, tissues);
          pstmtCisMapperPrimary.setString(i++, histone_root);
          pstmtCisMapperPrimary.setString(i++, histone_names);
          pstmtCisMapperPrimary.setString(i++, max_link_distances);
          pstmtCisMapperPrimary.setString(i++, expression_root);
          pstmtCisMapperPrimary.setString(i++, expression_file_type);
          pstmtCisMapperPrimary.setString(i++, annotation_file_name);
          pstmtCisMapperPrimary.setString(i++, annotation_type);
          pstmtCisMapperPrimary.setString(i++, transcript_types);
          pstmtCisMapperPrimary.setString(i++, min_feature_count);
          pstmtCisMapperPrimary.setString(i++, min_max_expression);
          pstmtCisMapperPrimary.executeUpdate();
          logger.log(Level.FINE, "Loaded CisMapper Listing: " + name);
        }
      }
      // close the prepared statements
      pstmtCategory.close();
      pstmtListing.close();
      pstmtCisMapperPrimary.close();
      pstmtCisMapperSecondary.close();
    } finally {
      if (in != null) {
        try {
          in.close();
        } catch (IOException e) {
          // ignore
        }
      }
    } // try
  } // importCisMapperTSV
} // class CisMapperDBList 
