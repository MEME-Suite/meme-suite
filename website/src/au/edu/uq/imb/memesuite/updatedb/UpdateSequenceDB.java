package au.edu.uq.imb.memesuite.updatedb;

import au.edu.uq.imb.memesuite.util.MultiSourceStatus;
import au.edu.uq.imb.memesuite.util.SemanticVersion;
import com.martiansoftware.jsap.*;
import com.martiansoftware.jsap.stringparsers.FileStringParser;
import org.sqlite.SQLiteConfig;
import org.sqlite.SQLiteDataSource;

import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.sql.Connection;
import java.sql.ResultSet;
import java.sql.SQLException;
import java.sql.Statement;
import java.text.DateFormat;
import java.text.SimpleDateFormat;
import java.util.*;
import java.util.concurrent.*;
import java.util.concurrent.locks.ReentrantReadWriteLock;
import java.util.logging.FileHandler;
import java.util.logging.Level;
import java.util.logging.Logger;
import java.util.logging.SimpleFormatter;

import static au.edu.uq.imb.memesuite.db.SQL.*;

/**
 * Updates sequence databases
 */
public class UpdateSequenceDB {

  private static Logger logger = Logger.getLogger("au.edu.uq.imb.memesuite.updatedb");

  private static SQLiteDataSource getDBSource(File db_file) throws ClassNotFoundException {
    SQLiteDataSource ds;
    Class.forName("org.sqlite.JDBC");
    SQLiteConfig config = new SQLiteConfig();
    config.enforceForeignKeys(true);
    config.setReadOnly(false);
    ds = new SQLiteDataSource(config);
    ds.setUrl("jdbc:sqlite:" + db_file);
    return ds;
  }

  private static void setupTables(Logger logger, SQLiteDataSource ds) throws SQLException {
    logger.log(Level.INFO, "Creating database tables.");
    Connection connection = null;
    try {
      connection = ds.getConnection();
      Statement statement = connection.createStatement();
      logger.log(Level.INFO, "Creating category table");
      statement.executeUpdate(CREATE_TBL_CATEGORY);
      logger.log(Level.INFO, "Creating listing table");
      statement.executeUpdate(CREATE_TBL_LISTING);
      logger.log(Level.INFO, "Creating sequence table");
      statement.executeUpdate(CREATE_TBL_SEQUENCE_FILE);
      logger.log(Level.INFO, "Declaring the schema version");
      statement.executeUpdate(DECLARE_VERSION);
      statement.close();
      connection.close();
      connection = null;
    } finally {
      if (connection != null) {
        try {
          connection.close();
        } catch (SQLException e) {
          logger.log(Level.WARNING, "Failed to close connection to database.");
        }
      }
    }
    logger.log(Level.INFO, "Successfully created database tables.");
  }

  private static class TableSchema {
    private String name;
    private Map<String,String> columns;
    public TableSchema(String name) {
      this.name = name;
      columns = new TreeMap<String, String>();
    }
    public TableSchema addCol(String name, String type) {
      columns.put(name, type);
      return this;
    }
    public boolean validate(Logger logger, Connection connection) throws SQLException {
      Statement statement = connection.createStatement(); //TODO this should be a prepared statement
      ResultSet resultSet = statement.executeQuery("PRAGMA table_info(" + this.name + ")");
      int columnCount = 0;
      boolean ok = true;
      while (resultSet.next()) {
        String col_name = resultSet.getString(2);
        String col_type = resultSet.getString(3);
        if (columns.containsKey(col_name)) {
          if (!columns.get(col_name).equals(col_type)) {
            ok = false;
            logger.log(Level.WARNING, "Table " + name + " column " + col_name +
                " has unexpected type. Expected " + columns.get(col_name) + " but got " + col_type);
          }
          columnCount++;
        }
      }
      if (columnCount < this.columns.size()) {
        logger.log(Level.WARNING, "Table " + name + " is missing expected columns.");
        ok = false;
      }
      return ok;
    }
  }

  private static SemanticVersion queryDbVersion(Connection connection) throws SQLException {
    String version = "";
    Statement statement = connection.createStatement();
    ResultSet resultSet = statement.executeQuery(QUERY_VERSION);
    if (resultSet.next()) {
      version = resultSet.getString(1);
    }
    resultSet.close();
    statement.close();
    try {
      return SemanticVersion.parse(version);
    } catch (IllegalArgumentException e) {
      return null;
    }
  }

  private static boolean validateTables(Logger logger, SQLiteDataSource ds) throws SQLException {
    boolean ok = true;
    TableSchema[] schemas = new TableSchema[] {
        new TableSchema("tblCategory").addCol("id", "INTEGER").addCol("name", "TEXT"),
        new TableSchema("tblListing").addCol("id", "INTEGER").
            addCol("categoryId", "INTEGER").addCol("name", "TEXT").
            addCol("description", "TEXT"),
        new TableSchema("tblSequenceFile").addCol("id", "INTEGER").
            addCol("retriever", "INTEGER").addCol("listingId", "INTEGER").
            addCol("alphabet", "INTEGER").addCol("edition", "INTEGER").
            addCol("version", "TEXT").addCol("description", "TEXT").
            addCol("fileSeq", "TEXT").addCol("fileBg", "TEXT").
            addCol("sequenceCount", "INTEGER").addCol("totalLen", "INTEGER").
            addCol("minLen", "INTEGER").addCol("maxLen", "INTEGER").
            addCol("avgLen", "REAL").addCol("stdDLen", "REAL")
    };
    Connection connection = null;
    try {
      connection = ds.getConnection();
      SemanticVersion version = queryDbVersion(connection);
      if (version == null) {
        logger.log(Level.SEVERE, "The database schema version is missing or invalid.");
        ok = false;
      } else if (version.compareTo(SCHEMA_VERSION) < 0) {
        // In future this is where we will upgrade old versions
        logger.log(Level.SEVERE, "The database schema is older than handled by this program.");
        ok = false;
      } else if (version.compareTo(SCHEMA_VERSION) > 0) {
        logger.log(Level.SEVERE, "The database schema is newer than handled by this program.");
        ok = false;
      }
      // check that at least the fields we require are present
      for (TableSchema schema : schemas) {
        ok &= schema.validate(logger, connection);
      }
      connection.close();
      connection = null;
    } finally {
      if (connection != null) {
        try {
          connection.close();
        } catch (SQLException e) {
          logger.log(Level.WARNING, "Failed to close connection to database.");
        }
      }
    }
    return ok;
  }

  public static void update(File bin_dir, File db_dir,
      boolean ensembl, boolean genbank, boolean rsat, boolean ucsc)
      throws IOException, ClassNotFoundException, SQLException {
    boolean newDB;
    logger.log(Level.INFO, "Commencing update of sequence databases in " + db_dir);
    File db_file = new File(db_dir, "fasta_db.sqlite");
    if ((newDB = db_file.createNewFile())) {
      logger.log(Level.INFO, "Creating a new sqlite database");
    }
    ReentrantReadWriteLock dbLock = new ReentrantReadWriteLock();
    SQLiteDataSource ds = getDBSource(db_file);
    dbLock.writeLock().lock();
    try {
      if (newDB) {
        setupTables(logger, ds);
      } else {
        if (!validateTables(logger, ds)) {
          logger.log(Level.SEVERE, "Aborted update of sequence databases due to incompatible or invalid database.");
          return;
        }
      }
    } finally {
      dbLock.writeLock().unlock();
    }
    MultiSourceStatus multiStatus = new MultiSourceStatus(250, 5000, 500);
    ExecutorService sequenceWorker = Executors.newSingleThreadExecutor();
    List<Callable<Void>> downloaders = new ArrayList<Callable<Void>>();
    if (ucsc) downloaders.add(new UCSCGenomeUpdater(ds, dbLock, bin_dir, db_dir,
        sequenceWorker, multiStatus));
    if (ensembl) downloaders.add(new EnsemblUpdater(ds, dbLock, bin_dir, db_dir,
        sequenceWorker, multiStatus));
    if (genbank) downloaders.add(new GenbankUpdater(ds, dbLock, bin_dir, db_dir,
        sequenceWorker, multiStatus, Arrays.asList("Bacteria", "Fungi")));
    if (rsat) downloaders.add(new RsatUpdater(ds, dbLock, bin_dir, db_dir,
        sequenceWorker, multiStatus, 30, -1000, 200));
    ExecutorService downloadWorkers = Executors.newFixedThreadPool(downloaders.size());
    List<Future<Void>> downloaderTasks = new ArrayList<Future<Void>>();
    for (Callable<Void> callable : downloaders) {
      downloaderTasks.add(downloadWorkers.submit(callable));
    }
    downloadWorkers.shutdown();
    for (Future<Void> future : downloaderTasks) {
      try {
        future.get();
      } catch (InterruptedException e) {
        break;
      } catch (CancellationException e) { /* ignore */
      } catch (ExecutionException e) { /* ignore */ }
    }
    downloadWorkers.shutdownNow();
    sequenceWorker.shutdownNow();
    // we want to be the last thread to exit so wait for all the others
    while (true) {
      try {
        if (sequenceWorker.awaitTermination(1, TimeUnit.DAYS) && downloadWorkers.awaitTermination(1, TimeUnit.DAYS)) {
          break;
        }
      } catch (InterruptedException e) {
        // ignore
      }
    }
    logger.log(Level.INFO, "Finished update of sequence databases in " + db_dir);
    System.out.println();
  }

  private static Level getLevel(int log_level) {
    switch (log_level) {
      case 1: return Level.SEVERE;
      case 2: return Level.WARNING;
      case 3: return Level.INFO;
      case 4: return Level.CONFIG;
      case 5: return Level.FINE;
      case 6: return Level.FINER;
      case 7: return Level.FINEST;
    }
    return log_level <= 0 ? Level.OFF : Level.ALL;
  }

  private static String getLogPattern(File db_dir) {
    DateFormat dateFormat = new SimpleDateFormat("yyyy-MM-dd");
    String today = dateFormat.format(new Date());
    return new File(db_dir, "update_" + today + "_").getPath() + "%u.log";
  }

  public static void main(String[] args) throws JSAPException, IOException, ClassNotFoundException, SQLException {
    StringParser FILE_PARSER = FileStringParser.getParser().setMustBeFile(true);
    StringParser DIR_PARSER = FileStringParser.getParser().setMustBeDirectory(true);
    SimpleJSAP jsap = new SimpleJSAP(
      "UpdateSequenceDB",
      "Update sequence databases; optionally remove old databases.",
      new Parameter[] {
        new Switch("disable_ensembl").setLongFlag("no_ensembl").
            setHelp("Disable downloading genomes from Ensembl."),
        new Switch("disable_genbank").setLongFlag("no_genbank").
            setHelp("Disable downloading genomes from GenBank."),
        new Switch("disable_rsat").setLongFlag("no_rsat").
            setHelp("Disable downloading upstream sequences from RSAT."),
        new Switch("disable_ucsc").setLongFlag("no_ucsc").
            setHelp("Disable downloading genomes from UCSC"),
        new FlaggedOption("bin_dir").setStringParser(DIR_PARSER).
            setLongFlag("bin").setShortFlag('b').
            setHelp("Specify the path to the bin directory where the " +
                "fasta-get-markov tool can be located."),
        new FlaggedOption("log_file").setStringParser(FILE_PARSER)
            .setLongFlag("log").setShortFlag('l')
            .setHelp("Specify the file that logging should be written to, " +
                "otherwise create a log file in db directory."),
        new FlaggedOption("log_level").setStringParser(JSAP.INTEGER_PARSER)
            .setLongFlag("verbosity").setShortFlag('v').setDefault("3")
            .setHelp("Specify the logging level [1-8]."),
        new UnflaggedOption("db_dir").setStringParser(DIR_PARSER).setRequired(true)
            .setHelp("Specify the directory containing the databases.")
      }
    );
    JSAPResult config = jsap.parse(args);
    if (jsap.messagePrinted()) {
      System.exit(1);
    }
    // determine bin dir
    File bin_dir = null;
    if (config.contains("bin_dir")) {
      bin_dir = config.getFile("bin_dir");
    } else if (System.getenv("MEME_BIN_DIR") != null) {
      bin_dir = new File(System.getenv("MEME_BIN_DIR"));
    } else {
      // look for MemeSuite.properties
      InputStream inStream = Thread.currentThread().getContextClassLoader().getResourceAsStream("MemeSuite.properties");
      if (inStream != null) {
        Properties properties = new Properties();
        properties.load(inStream);
        if (properties.containsKey("bin.dir")) {
          bin_dir = new File(properties.getProperty("bin.dir"));
        }
      }
    }
    found:
    if (bin_dir == null) {
      // search path
      String path_var = System.getenv("PATH");
      String[] exe_paths = path_var.split(File.pathSeparator);
      for (String exe_path : exe_paths) {
        File fastaGetMarkov = new File(exe_path, "fasta-get-markov");
        if (fastaGetMarkov.exists() && fastaGetMarkov.canExecute()) {
          bin_dir = new File(exe_path);
          break found;
        }
      }
      System.err.println("Can not find runnable fasta-get-markov program in path.");
      System.exit(1);
    } else {
      File fastaGetMarkov = new File(bin_dir, "fasta-get-markov");
      if (!fastaGetMarkov.exists() || !fastaGetMarkov.canExecute()) {
        System.err.println("Can not find runnable fasta-get-markov program at location " + bin_dir);
        System.exit(1);
      }
    }

    File db_dir = config.getFile("db_dir");
    // create the database directory if it doesn't exist
    if (!db_dir.exists() && !db_dir.mkdirs()) {
      System.err.println("Unable to create database directory!");
      System.exit(1);
    }
    File log_dir = new File(db_dir, "logs");
    if (!log_dir.exists() && !log_dir.mkdir()) {
      System.err.println("Unable to create log directory!");
      System.exit(1);
    }

    // configure the logger
    Level level = getLevel(config.getInt("log_level"));
    String logPattern;
    if (config.contains("log_file")) {
      logPattern = config.getFile("log_file").getPath();
    } else {
      logPattern = getLogPattern(log_dir);
    }
    FileHandler handler = new FileHandler(logPattern);
    handler.setFormatter(new SimpleFormatter());
    logger.addHandler(handler);
    logger.setLevel(level);
    logger.setUseParentHandlers(false);

    update(bin_dir, db_dir,
        !config.getBoolean("disable_ensembl"),
        !config.getBoolean("disable_genbank"),
        !config.getBoolean("disable_rsat"),
        !config.getBoolean("disable_ucsc"));
  }
}
