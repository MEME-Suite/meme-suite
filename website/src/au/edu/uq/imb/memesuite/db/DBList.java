package au.edu.uq.imb.memesuite.db;

import java.io.Closeable;
import java.io.File;
import java.util.EnumSet;
import java.util.Iterator;
import java.sql.*;

import au.edu.uq.imb.memesuite.data.Alphabet;
import org.sqlite.*;

import static au.edu.uq.imb.memesuite.db.SQL.*;

public class DBList {
  protected File db;
  protected SQLiteDataSource ds;
  private boolean isSequenceDb;
  private boolean isMotifDb;

  public DBList(File db) throws ClassNotFoundException {
    Class.forName("org.sqlite.JDBC");
    SQLiteConfig config = new SQLiteConfig();
    config.enforceForeignKeys(true);
    config.setReadOnly(true);
    this.ds = new SQLiteDataSource(config);
    this.ds.setUrl("jdbc:sqlite:" + db);
    this.db = db;
    isSequenceDb = false;
    isMotifDb = false;
    Connection connection = null;
    try {
      Statement st;
      ResultSet rs;
      connection = ds.getConnection();
      st = connection.createStatement();
      rs = st.executeQuery(IS_SEQUENCE_DB);
      isSequenceDb = rs.next();
      rs.close();
      rs = st.executeQuery(IS_MOTIF_DB);
      isMotifDb = rs.next();
      rs.close();
      st.close();
      connection.close();
      connection = null;
    } catch (SQLException e) {
      // ignore exception
    } finally {
      if (connection != null) {
        try {
          connection.close();
        } catch (SQLException e) {
          // ignore exception
        }
      }
    }
  }

  public CategoryView getCategories() {
    return new CategoryView();
  }

  public ListingView getListings(long categoryId, boolean shortOnly,
      EnumSet<Alphabet> allowedAlphabets) {
    if (allowedAlphabets == null) throw new NullPointerException(
        "Parameter allowedAlphabets must not be null.");
    if (allowedAlphabets.isEmpty()) throw new IllegalArgumentException(
        "At least one allowed alphabet must be supplied.");
    return new ListingView(categoryId, shortOnly, allowedAlphabets);
  }

  public ListingView getListings(long categoryId) {
    return new ListingView(categoryId, false, EnumSet.allOf(Alphabet.class));
  }

  /**
   * Class for providing an iterator view of a list of objects retrieved from a 
   * database
   */
  protected abstract class View<E> implements Iterator<E>, Closeable {
    /** Connection to the database. */
    protected Connection conn;
    /** Result set to be iterated over.
     * Note that other queries may be done to fully resolve the objects. */
    protected ResultSet rset;
    /** The current object. */
    protected E current;
    /** A store for the first error that occurs */
    protected SQLException firstError;

    /**
     * Construct a view.
     * Subclasses should call connect after doing their initialisation.
     */
    public View() {
    }

    /**
     * Run a query to create a result set for iterating over.
     */
    protected abstract ResultSet query(Connection conn) throws SQLException;

    /**
     * Connect to the database and query the database for the list to iterate over.
     */
    protected void connect() {
      boolean error = true;
      this.conn = null;
      this.firstError = null;
      try {
        this.conn = DBList.this.ds.getConnection();
        this.rset = this.query(this.conn);
        this.loadNext();
        error = false;
      } catch (SQLException e) {
        if (this.firstError == null) this.firstError = e;
      } finally {
        if (error && conn != null) {
          try {
            conn.close();
          } catch (SQLException e) {
            //ignore
          }
        }
      }
    }

    /**
     * Read values from a result set to construct a storage object.
     */
    protected abstract E constructData(ResultSet rset) throws SQLException;

    /**
     * Load the next object from the result set.
     */
    protected void loadNext() {
      if (this.conn == null) throw new IllegalStateException("The connection has been closed");
      this.current = null;
      try {
        if (this.rset.next()) {
          this.current = constructData(this.rset);
        } else {
          this.close();
        }
      } catch (SQLException e) {
        if (this.firstError == null) this.firstError = e;
      }
    }

    /**
     * Check if there are any more objects to iterate over.
     */
    public boolean hasNext() {
      return (this.current != null);
    }

    /**
     * Returns the next object or null if there are no more objects.
     */
    public E next() {
      if (this.current == null) return null;
      E c = this.current;
      this.loadNext();
      return c;
    }

    /**
     * Unsupported operation.
     */
    public void remove() {
      throw new UnsupportedOperationException("Remove is not supported");
    }

    /**
     * Close the connection to the database.
     */
    public void close() {
      if (this.conn != null) {
        try {
          this.conn.close();
          this.conn = null;
        } catch (SQLException e) {
          if (this.firstError == null) this.firstError = e;
        }
      }
    }

    /**
     * Check if a error is stored.
     */
    public boolean hasError() {
      return this.firstError != null;
    }

    /**
     * Get the first error.
     */
    public SQLException getError() {
      return this.firstError;
    }

  }

  public class CategoryView extends View<Category> {

    public CategoryView() {
      connect();
    }

    protected ResultSet query(Connection conn) throws SQLException {
      PreparedStatement pstmt = this.conn.prepareStatement(SQL.SELECT_CATEGORIES);
      return pstmt.executeQuery();
    }

    protected Category constructData(ResultSet rset) throws SQLException {
      long id = rset.getLong(1);
      String name = rset.getString(2);
      return new Category(id, name);
    }
  }

  public class ListingView extends View<Listing> {
    protected long categoryId;
    protected boolean shortOnly;
    protected int allowedAlphabets;

    public ListingView(long categoryId, boolean shortOnly, EnumSet<Alphabet> allowedAlphabets) {
      this.categoryId = categoryId;
      this.shortOnly = shortOnly;
      this.allowedAlphabets = 0;
      for (Alphabet alph : allowedAlphabets) {
        this.allowedAlphabets |= (1 << alph.ordinal());
      }
      connect();
    }

    protected ResultSet query(Connection conn) throws SQLException {
      PreparedStatement ps;
      if (isMotifDb) {
        ps = this.conn.prepareStatement(SELECT_MOTIF_LISTINGS_OF_CATEGORY);
        ps.setLong(1, categoryId);
        ps.setInt(2, allowedAlphabets);
      } else if (isSequenceDb) {
        ps = this.conn.prepareStatement(SELECT_SEQUENCE_LISTINGS_OF_CATEGORY);
        ps.setLong(1, categoryId);
        ps.setInt(2, allowedAlphabets);
        ps.setBoolean(3, shortOnly);
      } else {
        ps = this.conn.prepareStatement(SELECT_LISTINGS_OF_CATEGORY);
        ps.setLong(1, categoryId);
      }
      return ps.executeQuery();
    }

    protected Listing constructData(ResultSet rset) throws SQLException {
      long id = rset.getLong(1);
      String name = rset.getString(2);
      String description = rset.getString(3);
      return new Listing(id, name, description);
    }
  }


}
