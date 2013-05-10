package au.edu.uq.imb.memesuite;

import java.io.*;
import java.util.ArrayList;
import java.util.List;
import java.util.Set;
import java.util.TreeSet;
import java.util.concurrent.TimeUnit;
import java.util.regex.*;
import java.sql.*;

import org.sqlite.*;

import static au.edu.uq.imb.memesuite.SQL.*;

public class MotifDBList extends DatabaseList {
  protected File csv;
  protected File[] csvPaths;
  protected long refresh;
  protected long lastRefresh;

  protected MotifDBList(File db, File csv, File[] csvPaths, long lastRefresh, long refresh) throws ClassNotFoundException {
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
    loadMotifCSV(csv, this.db);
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
          loadMotifCSV(csv, this.db);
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
  public CategoryView getCategories() {
    this.refresh();
    return super.getCategories();
  }

  @Override
  public ListingView getListings(int categoryId) {
    this.refresh();
    return super.getListings(categoryId);
  }

  public MotifListing getMotifListing(int listingId) throws SQLException {
    Connection connection = null;
    PreparedStatement stmt = null;
    ResultSet rset = null;
    MotifListing motifList;
    try {
      // create a database connection
      connection = ds.getConnection();
      // get the name and description
      stmt = connection.prepareStatement(SELECT_LISTING);
      stmt.setLong(1, listingId);
      rset = stmt.executeQuery();
      if (!rset.next()) throw new SQLException("No listing by that ID");
      String name = rset.getString(1);
      String description = rset.getString(2);
      rset.close();
      rset = null;
      stmt.close();
      stmt = null;
      // get the motif files
      stmt = connection.prepareStatement(SELECT_MOTIFS_OF_LISTING);
      stmt.setLong(1, listingId);
      rset = stmt.executeQuery();
      ArrayList<MotifListingFile> files = new ArrayList<MotifListingFile>();
      while (rset.next()) {
        long id = rset.getLong(1);
        String fileName = rset.getString(2);
        int motifCount = rset.getInt(3);
        int totalCols = rset.getInt(4);
        int minCols = rset.getInt(5);
        int maxCols = rset.getInt(6);
        double avgCols = rset.getDouble(7);
        double stdDCols = rset.getDouble(8);
        files.add(new MotifListingFile(id, fileName, motifCount, totalCols, minCols, maxCols, avgCols, stdDCols));
      }
      rset.close();
      rset = null;
      stmt.close();
      stmt = null;
      connection.close();
      connection = null;
      motifList = new MotifListing(name, description, files);
    } finally {
      try {
        if(connection != null) connection.close();
      } catch(SQLException e) {
        // connection close failed.
        System.err.println(e);
      }
    }
    return motifList;
  }

  public static MotifDBList load() {
    return null; //TODO stub
  }

  public static MotifDBList load(File[] csvPaths, long refreshRate,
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
    loadMotifCSV(csv, db);
    return new MotifDBList(db, csv, csvPaths, System.currentTimeMillis(),
        refreshRateUnit.toMillis(refreshRate));
  }

  protected static void loadMotifCSV(File csv, File db) throws IOException, SQLException {
    Connection connection = null;
    SQLiteConfig config = new SQLiteConfig();
    config.enforceForeignKeys(true);
    try {
      // create a database connection
      SQLiteDataSource ds = new SQLiteDataSource(config);
      ds.setUrl("jdbc:sqlite:" + db);
      connection = ds.getConnection();
      createSchema(connection);
      if (csv != null) importMotifCSV(csv, connection);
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
    statement.executeUpdate(DROP_TBL_LISTING);
    statement.executeUpdate(DROP_TBL_CATEGORY);
    statement.executeUpdate(CREATE_TBL_CATEGORY);
    statement.executeUpdate(CREATE_TBL_LISTING);
    System.out.println("Generated tables");
  }

  protected static void importMotifCSV(File csv, Connection connection) throws IOException, SQLException {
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
      pstmtCategory = connection.prepareStatement(INSERT_CATEGORY, Statement.RETURN_GENERATED_KEYS);
      pstmtListing = connection.prepareStatement(INSERT_LISTING, Statement.RETURN_GENERATED_KEYS);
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
          pstmtListing.setInt(4, 1); // short
          pstmtListing.setInt(5, 3); // DNA / RNA
          pstmtListing.executeUpdate();
          // now get the listing Id
          ResultSet rs = pstmtListing.getGeneratedKeys();
          if (!rs.next()) throw new SQLException("Failed to get Listing Id.\n");
          long listingId = rs.getLong(1);
          rs.close();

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

  /**
   * This implements a file filter that supports glob syntax.
   * The motif_db.csv file can list motifs using glob syntax.
   * The original Perl implementation could handle this easily
   * but Java does not have a default way of filtering files
   * using globs.
   */
  protected static class GlobFilter implements FilenameFilter {
    private Pattern globPattern;
    public GlobFilter(String glob) {
      // Turn a list of whitespace separated globs into a regular expression.
      // Globs follow the following rules:
      // 1) '\' escapes the next character
      // 2) '?' matches exactly 1 unknown character
      // 3) '*' matches any number of unknown characters
      // 4) [characters] matches one of the characters
      //
      // I am not aware of any standard error handling rules so I'm going to do
      // the following:
      // 1) When '\' is the last character with no following character to
      //    escape it will be ignored.
      // 2) When '[', '*' or '?' is used inside brackets unescaped it will be
      //    treated as if escaped.
      // 3) When a opening bracket '[' is found but there is no closing
      //    bracket ']' then the opening bracket will be treated as if escaped.
      // 4) When a closing bracket ']' is found but there is no opening
      //    bracket '[' then the closing bracket will be treated as if escaped.
      // 5) When a character within brackets '[' ']' is repeated the second
      //    occurence will be ignored.
      //
      StringBuilder re = new StringBuilder(glob.length()*2);
      StringBuilder part = new StringBuilder(glob.length());
      Set<Character> chars = new TreeSet<Character>();
      boolean bracket = false;
      boolean escape = false;
      boolean space = true;
      int pipePos = 0;
      re.append("^(?:");
      for (int i = 0; i < glob.length(); i++) {
        char c = glob.charAt(i);
        if (space) {
          if (Character.isWhitespace(c)) continue;
          space = false;
        }
        if (escape) {
          if (bracket) {
            chars.add(c);
          }
          part.append(c);
          escape = false;
        } else {
          if (c == '\\') {
            escape = true;
          } if (Character.isWhitespace(c)) {
            // finish pattern
            re.append(Pattern.quote(part.toString()));
            re.append("|");
            pipePos = re.length();
            // reset to begin new pattern
            space = true;
            bracket = false;
            escape = false;
            part.setLength(0);
          } else if (bracket) {
            if (c == ']') {
              part.setLength(0);
              for (Character ch : chars) part.append(ch);
              re.append('[');
              re.append(Pattern.quote(part.toString()));
              re.append(']');
              bracket = false;
              part.setLength(0);
              continue;
            } else {
              chars.add(c);
            }
          } else {
            if (c == '[') {
              re.append(Pattern.quote(part.toString()));
              part.setLength(0);
              part.append('[');
              chars.clear();
              bracket = true;
            } else if (c == '?') {
              re.append(Pattern.quote(part.toString()));
              re.append('.');
              part.setLength(0);
            } else if (c == '*') {
              re.append(Pattern.quote(part.toString()));
              re.append(".*");
              part.setLength(0);
            } else {
              part.append(c);
            }
          }
        }
      }
      re.append(Pattern.quote(part.toString()));
      if (re.length() == pipePos) {
        // remove last pipe character
        re.deleteCharAt(re.length() - 1);
      }
      re.append(")$");
      this.globPattern = Pattern.compile(re.toString());
    }

    public boolean accept(File dir, String name) {
      return this.globPattern.matcher(name).matches();
    }
  }
  
}
