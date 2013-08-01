package au.edu.uq.imb.memesuite.db;

import java.io.*;
import java.util.concurrent.TimeUnit;
import java.util.regex.*;
import java.util.EnumSet;
import java.sql.*;

import au.edu.uq.imb.memesuite.data.Alphabet;
import org.sqlite.*;

public class GomoDBList extends DBList {
  protected File csv;
  protected File[] csvPaths;
  protected long refresh;
  protected long lastRefresh;

  protected GomoDBList(File db, File csv, File[] csvPaths, long lastRefresh, long refresh) throws ClassNotFoundException {
    super(db);
    this.csvPaths = csvPaths;
    this.lastRefresh = lastRefresh;
    this.refresh = refresh;
  }

  /**
   * Forces the reloading of the CSV file
   */
  public void reload() throws IOException, SQLException {
    File csv = null;
    for (int i = 0; i < this.csvPaths.length; i++) {
      if (this.csvPaths[i].isFile()) {
        csv = this.csvPaths[i];
        break;
      }
    }
    loadGomoCSV(csv, this.db);
    this.csv = csv;
  }

  protected void refresh() {
    if (System.currentTimeMillis() > (this.lastRefresh + this.refresh)) {
      File csv = null;
      for (int i = 0; i < this.csvPaths.length; i++) {
        if (this.csvPaths[i].isFile()) {
          csv = this.csvPaths[i];
          break;
        }
      }
      // check for modifications
      try {
        if (csv != this.csv || (csv != null && csv.lastModified() > this.db.lastModified())) {
          loadGomoCSV(csv, this.db);
          this.csv = csv;
        }
        this.lastRefresh = System.currentTimeMillis();
      } catch (IOException e) {
        // ignore
      } catch (SQLException e) {
        // ignore
      }
    }
  }

  @Override
  public View<Category> getCategories() {
    this.refresh();
    return super.getCategories();
  }

  @Override
  public View<Listing> getListings(long categoryId, boolean shortOnly,
      EnumSet<Alphabet> allowedAlphabets) {
    this.refresh();
    return super.getListings(categoryId, shortOnly, allowedAlphabets);
  }

  @Override
  public View<Listing> getListings(long categoryId) {
    this.refresh();
    return super.getListings(categoryId);
  }

  public static GomoDBList load() {
    return null; //TODO stub
  }

  public static GomoDBList load(File[] csvPaths, long refreshRate,
      TimeUnit refreshRateUnit) throws ClassNotFoundException, IOException, SQLException {
    File db = File.createTempFile("motif_db_", ".sqlite");
    db.deleteOnExit();
    File csv = null;
    for (int i = 0; i < csvPaths.length; i++) {
      if (csvPaths[i].isFile()) {
        csv = csvPaths[i];
        break;
      }
    }
    loadGomoCSV(csv, db);
    return new GomoDBList(db, csv, csvPaths, System.currentTimeMillis(),
        refreshRateUnit.toMillis(refreshRate));
  }

  protected static void loadGomoCSV(File csv, File db) throws IOException, SQLException {
    Connection connection = null;
    SQLiteConfig config = new SQLiteConfig();
    config.enforceForeignKeys(true);
    try {
      // create a database connection
      SQLiteDataSource ds = new SQLiteDataSource(config);
      ds.setUrl("jdbc:sqlite:" + db);
      connection = ds.getConnection();
      createSchema(connection);
      if (csv != null) importGomoCSV(csv, connection);
      connection.close();
    } finally {
      try {
        if(connection != null) connection.close();
      } catch(SQLException e) {
        // connection close failed.
        System.err.println(e);
      }
    }
  }

  protected static void createSchema(Connection connection) throws SQLException {
    Statement statement = connection.createStatement();
    statement.setQueryTimeout(30);  // set timeout to 30 sec.
    statement.executeUpdate(SQL.DROP_TBL_LISTING);
    statement.executeUpdate(SQL.DROP_TBL_CATEGORY);
    statement.executeUpdate(SQL.CREATE_TBL_CATEGORY);
    statement.executeUpdate(SQL.CREATE_TBL_LISTING);
    System.out.println("Generated tables");
  }

  protected static void importGomoCSV(File csv, Connection connection) throws IOException, SQLException {
    String line;
    Long categoryId = null;
    Pattern emptyLine = Pattern.compile("^\\s*$");
    Pattern commentLine = Pattern.compile("^#");
    boolean autoCommitMode = true;
    BufferedReader in = null;
    PreparedStatement pstmtCategory = null;
    PreparedStatement pstmtListing = null;
    try {
      // turn off autocommit mode
      autoCommitMode = connection.getAutoCommit();
      connection.setAutoCommit(false);
      // open the csv file for reading
      in = new BufferedReader(new InputStreamReader(new FileInputStream(csv), "UTF-8"));
      // create the prepared statements
      pstmtCategory = connection.prepareStatement(SQL.INSERT_CATEGORY, Statement.RETURN_GENERATED_KEYS);
      pstmtListing = connection.prepareStatement(SQL.INSERT_LISTING);
      // now read the csv file
      while ((line = in.readLine()) != null) {
        // skip any empty lines or comments
        if (emptyLine.matcher(line).find()) continue;
        if (commentLine.matcher(line).find()) continue;
        // check we have enough items on the line to do something
        String[] values = line.split(",");
        if (values.length < 5) {
          System.err.println("CSV line has " + values.length + " values but expected at least 5.");
          continue;
        }
        // check that a name was supplied
        if (emptyLine.matcher(values[4]).find()) {
          System.err.println("CSV line has no entry for name column.");
          continue;
        }
        // test to see if we have a category or a selectable listing
        if (emptyLine.matcher(values[0]).find()) {
          // category
          String name = values[4];
          pstmtCategory.setString(1, name);
          pstmtCategory.executeUpdate();
          // now get the category Id
          ResultSet rs = pstmtCategory.getGeneratedKeys();
          if (!rs.next()) throw new SQLException("Failed to get Category Id.\n");
          categoryId = rs.getLong(1);
          rs.close();
          System.out.println("Added Category: " + name);
        } else {
          // listing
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
          String filesPattern = values[0];
          String name = values[4];
          String description = (values.length > 5 ? values[5] : "");
          pstmtListing.setLong(1, categoryId);
          pstmtListing.setString(2, name);
          pstmtListing.setString(3, description);
          pstmtListing.executeUpdate();
          System.out.println("Added Listing: " + name);
        }
      }
      // close the prepared statements
      pstmtCategory.close();
      pstmtListing.close();
      // close the input file
      in.close();
      // try to commit the results
      connection.commit();
      System.out.println("Commiting changes");
      // return the auto commit mode to the original value
      connection.setAutoCommit(autoCommitMode);
    } catch (SQLException e) {
      try {
        connection.rollback();
      } catch (SQLException e2) {
        // ignore
      }
    } catch (IOException e) {
      try {
        connection.rollback();
      } catch (SQLException e2) {
        // ignore
      }
    } finally {
      if (pstmtCategory != null) {
        try {
          pstmtCategory.close();
        } catch (SQLException e) {
          // ignore
        }
      }
      if (pstmtListing != null) {
        try {
          pstmtListing.close();
        } catch (SQLException e) {
          // ignore
        }
      }
      if (in != null) {
        try {
          in.close();
        } catch (IOException e) {
          // ignore
        }
      }
      try {
        connection.setAutoCommit(autoCommitMode);
      } catch (SQLException e) {
        // ignore
      }
    }
  }

  
}

