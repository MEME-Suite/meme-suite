package au.edu.uq.imb.memesuite.updatedb;

import au.edu.uq.imb.memesuite.data.Alphabet;
import au.edu.uq.imb.memesuite.db.*;
import au.edu.uq.imb.memesuite.util.MultiSourceStatus;
import au.edu.uq.imb.memesuite.util.Progress;
import au.edu.uq.imb.memesuite.util.SemanticVersion;
import com.martiansoftware.jsap.*;
import com.martiansoftware.jsap.stringparsers.FileStringParser;
import org.sqlite.SQLiteConfig;
import org.sqlite.SQLiteDataSource;

import javax.naming.ConfigurationException;
import java.io.*;
import java.lang.reflect.Constructor;
import java.lang.reflect.InvocationTargetException;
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
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import static au.edu.uq.imb.memesuite.db.SQL.*;
import static au.edu.uq.imb.memesuite.util.MultiSourceStatus.*;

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
      Statement statement = connection.createStatement();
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

  private static class ShutdownCmd implements CmdHandler {
    private static final Pattern EXIT_CMD_RE = Pattern.compile(
        "^(?:exit|stop|shutdown)(?:\\s.*)?$", Pattern.CASE_INSENSITIVE);
    private static final CmdHelp EXIT_INFO =
        new CmdHelp("exit", "Stops downloads, finishes processing sequences and performs an orderly shutdown.");
    private ExecutorService downloadWorkers;

    public ShutdownCmd(ExecutorService downloadWorkers) {
      this.downloadWorkers = downloadWorkers;
    }

    @Override
    public CmdResult command(String command) {
      Matcher m = EXIT_CMD_RE.matcher(command);
      if (m.matches()) {
        downloadWorkers.shutdownNow();
        return CmdResult.STATUS_MODE;
      } else {
        return CmdResult.UNHANDLED;
      }
    }

    @Override
    public List<CmdHelp> getHelp() {
      return Arrays.asList(EXIT_INFO);
    }
  }

  public static void update(MultiSourceStatus status, File bin_dir, File db_dir, List<String> updaters)
      throws IOException, ClassNotFoundException, SQLException, NoSuchMethodException,
      InstantiationException, IllegalAccessException, InvocationTargetException {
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
    ExecutorService sequenceWorker = Executors.newSingleThreadExecutor();

    List<Future<?>> downloaderTasks = new ArrayList<Future<?>>();
    if (updaters.size() > 0) {
      ExecutorService downloadWorkers = Executors.newFixedThreadPool(updaters.size());
      for (String className : updaters) {
        try {
          Class<?> updaterClass = Class.forName(className);
          Constructor<?> updaterConstructor = updaterClass.getConstructor(
              SQLiteDataSource.class, ReentrantReadWriteLock.class, File.class,
              File.class, ExecutorService.class, MultiSourceStatus.class);
          Object updater = updaterConstructor.newInstance(ds, dbLock, bin_dir,
              db_dir, downloadWorkers, status);
          downloaderTasks.add(downloadWorkers.submit((Callable<?>)updater));
        } catch (Exception e) {
          logger.log(Level.SEVERE, "Failed to start " + className, e);
        }
      }
      downloadWorkers.shutdown();
      status.registerCmdHandler("shutdown", new ShutdownCmd(downloadWorkers));
      for (Future<?> future : downloaderTasks) {
        try {
          future.get();
        } catch (InterruptedException e) {
          break;
        } catch (CancellationException e) { /* ignore */
        } catch (ExecutionException e) { /* ignore */ }
      }
      status.deregisterCmdHandler("shutdown");
      downloadWorkers.shutdownNow();
      while (true) { // we want to be the last thread to exit so wait for all the others
        try {
          if (downloadWorkers.awaitTermination(1, TimeUnit.DAYS)) break;
        } catch (InterruptedException e) { /* ignore */ }
      }
    }
    sequenceWorker.shutdown(); // allow all sequences to be processed
    while (true) { // we want to be the last thread to exit so wait for all the others
      try {
        if (sequenceWorker.awaitTermination(1, TimeUnit.DAYS)) break;
      } catch (InterruptedException e) { /* ignore */ }
    }
    logger.log(Level.INFO, "Finished update of sequence databases in " + db_dir);
  }

  private static String replaceComma(String value) {
    return value.replace(",", "&#44;").replace("\n", "&#10;");
  }
  private static String y(boolean value) {
    return value ? "yes" : "no";
  }

  public static void generateCSV(MultiSourceStatus status, File db_dir, File csv_file) {
    logger.log(Level.INFO, "Generating CSV for sequence databases in " + db_dir);
    Progress progress = new Progress(status, "Generating CSV");
    progress.setTask("Loading sequence database");
    File db = new File(db_dir, "fasta_db.sqlite");
    boolean anyError = false;
    if (db.exists() && db.isFile()) {
      try {
        logger.log(Level.INFO, "Loading sequence databases from \"" + db + "\"");
        SequenceDBList sequenceDB = new SequenceDBList(db);
        Writer out = null;
        try {
          progress.setTask("Writing CSV");
          out = new BufferedWriter(new OutputStreamWriter(new FileOutputStream(csv_file), "UTF-8"));
          out.append("#<db_root>,<prot?>,<nuc?>,<short_seqs?>,<db_menu_name>,<db_long_name>\n");
          DBList.View<Category> categoryView = null;
          DBList.View<Listing> listingView = null;
          SequenceDBList.SequenceVersionView versionView = null;
          try {
            progress.setTaskProgress(0, sequenceDB.countListings());
            categoryView = sequenceDB.getCategories();
            while (categoryView.hasNext()) {
              Category category = categoryView.next();
              if (categoryView.hasError()) throw categoryView.getError();
              logger.log(Level.FINE, "Writing category " + category.getName());
              out.append(",,,,-----").append(replaceComma(category.getName())).
                  append("-----,,,\n");

              listingView = sequenceDB.getListings(category.getID());
              while (listingView.hasNext()) {
                Listing listing = listingView.next();
                if (listingView.hasError()) throw listingView.getError();
                versionView = sequenceDB.getVersions(listing.getID());
                SequenceVersion version = versionView.next();
                if (versionView.hasError()) throw versionView.getError();
                versionView.close(); versionView = null;
                SequenceDB dnaSeqs = version.getSequenceFile(Alphabet.DNA);
                SequenceDB protSeqs = version.getSequenceFile(Alphabet.PROTEIN);
                String name = null;
                if (dnaSeqs != null) {
                  name = dnaSeqs.getSequenceName();
                } else if (protSeqs != null) {
                  name = protSeqs.getSequenceName();
                }
                if (name == null) continue;
                String baseName = name.substring(0, name.lastIndexOf('.'));
                boolean prot = protSeqs != null;
                boolean dna = dnaSeqs != null;
                boolean short_seqs = (dnaSeqs != null && dnaSeqs.getAverageLength() < 1000 && dnaSeqs.getMaxLength() < 5000);
                logger.log(Level.FINER, "Writing listing " + listing.getName());
                out.append(baseName).append(",").append(y(prot)).
                    append(",").append(y(dna)).append(",").append(y(short_seqs)).
                    append(",").append(replaceComma(listing.getName())).append(",").
                    append(replaceComma(listing.getDescription())).append("\n");
                progress.addTaskPartDone(1);
              }
              listingView.close(); listingView = null;
            }
            categoryView.close(); categoryView = null;
          } catch (SQLException e) {
            logger.log(Level.SEVERE, "Error accessing sequence database", e);
            progress.setTask("Error accessing sequence database - check logs!");
            anyError = true;
          } finally {
            if (categoryView != null) categoryView.close();
            if (listingView != null) listingView.close();
            if (versionView != null) versionView.close();
          }
          out.close(); out = null;
        } catch (IOException e) {
          logger.log(Level.SEVERE, "Error writing CSV file", e);
          progress.setTask("Error writing CSV file - check logs!");
          anyError = true;
        } finally {
          if (out != null) {
            try {
              out.close();
            } catch (IOException e) { /* ignore */ }
          }
        }
      } catch (ClassNotFoundException e) {
        logger.log(Level.SEVERE, "Error loading sequence database", e);
        progress.setTask("Error loading sequence database - check logs!");
        anyError = true;
      }
    } else {
      logger.log(Level.WARNING, "Unable to find sequence database");
      progress.setTask("Sequence database not found!");
    }
    if (anyError) {
      logger.log(Level.WARNING, "Errors occurred generating CSV for sequence databases");
    } else {
      logger.log(Level.INFO, "Successfully generated CSV for sequence databases");
    }
    progress.complete();
  }

  private static String b(boolean value) {
    return value ? "1" : "0";
  }

  private static void writeBinString(RandomAccessFile out, String string) throws IOException {
    byte[] utf8str = string.getBytes("UTF-8");
    out.writeInt(utf8str.length);
    out.write(utf8str);
  }

  private static void writeBinStrings(RandomAccessFile out, String ... fields) throws IOException {
    out.writeInt(fields.length);
    for (String field : fields) writeBinString(out, field);
  }

  private static void writeBinListing(RandomAccessFile out, SequenceDBList sequenceDB, Listing listing) throws SQLException, IOException {
    SequenceDBList.SequenceVersionView versionView = null;
    try {
      versionView = sequenceDB.getVersions(listing.getID());
      SequenceVersion version = versionView.next();
      if (versionView.hasError()) throw versionView.getError();
      versionView.close(); versionView = null;
      SequenceDB dnaSeqs = version.getSequenceFile(Alphabet.DNA);
      SequenceDB protSeqs = version.getSequenceFile(Alphabet.PROTEIN);
      String name = null;
      if (dnaSeqs != null) {
        name = dnaSeqs.getSequenceName();
      } else if (protSeqs != null) {
        name = protSeqs.getSequenceName();
      }
      if (name == null) return;
      String baseName = name.substring(0, name.lastIndexOf('.'));
      boolean prot = protSeqs != null;
      boolean dna = dnaSeqs != null;
      boolean short_seqs = (dnaSeqs != null && dnaSeqs.getAverageLength() < 1000 && dnaSeqs.getMaxLength() < 5000);
      writeBinStrings(out, baseName, b(prot), b(dna), b(short_seqs), listing.getName(), listing.getDescription());
    } finally {
      if (versionView != null) versionView.close();
    }
  }


  public static void generateCSVIndex(MultiSourceStatus status, File db_dir, File index_file) {
    logger.log(Level.INFO, "Generating CSV index for sequence databases in " + db_dir);
    Progress progress = new Progress(status, "Generating CSV index");
    progress.setTask("Loading sequence database");
    File db = new File(db_dir, "fasta_db.sqlite");
    boolean anyError = false;
    if (db.exists() && db.isFile()) {
      try {
        logger.log(Level.INFO, "Loading sequence databases from \"" + db + "\"");
        SequenceDBList sequenceDB = new SequenceDBList(db);
        RandomAccessFile out = null;
        try {
          final int INT_SIZE = 4;
          progress.setTask("Writing index");
          out = new RandomAccessFile(index_file, "rw");
          // truncate file
          out.setLength(0);
          // move to start
          out.seek(0);
          // write file format version
          out.writeInt(1);
          // write Category count and Listing count.
          int categoryCount = sequenceDB.countCategories();
          int totalListingCount = sequenceDB.countListings();
          progress.setTaskProgress(0, categoryCount + totalListingCount);
          out.writeInt(categoryCount);
          out.writeInt(totalListingCount);
          long categoryLoc = out.getFilePointer();
          long listingLoc = categoryLoc + categoryCount * INT_SIZE;
          // skip over category and listing index and write the category names
          out.seek((3 + categoryCount + totalListingCount) * INT_SIZE);
          DBList.View<Category> categoryView = null;
          try {
          // write the category names
            categoryView = sequenceDB.getCategories();
            while (categoryView.hasNext()) {
              Category category = categoryView.next();
              if (categoryView.hasError()) throw categoryView.getError();
              writeBinString(out, category.getName());
              progress.addTaskPartDone();
            }
            categoryView.close(); categoryView = null;
            // write the category listings
            categoryView = sequenceDB.getCategories();
            int entryIndex = 0;
            while (categoryView.hasNext()) {
              Category category = categoryView.next();
              if (categoryView.hasError()) throw categoryView.getError();
              long loc = out.getFilePointer();
              if (loc > Integer.MAX_VALUE) throw new Error("Indexes larger than 4 GB can't be created due to use of 4 byte offsets");
              out.seek(categoryLoc);
              out.writeInt((int) loc);
              categoryLoc = out.getFilePointer();
              out.seek(loc);
              int listingCount = sequenceDB.countListings(category.getID());
              out.writeInt(entryIndex);
              out.writeInt(listingCount);
              writeBinString(out, category.getName());
              DBList.View<Listing> listingView = null;
              try {
                listingView = sequenceDB.getListings(category.getID());
                while (listingView.hasNext()) {
                  Listing listing = listingView.next();
                  if (listingView.hasError()) throw listingView.getError();
                  loc = out.getFilePointer();
                  if (loc > Integer.MAX_VALUE) throw new Error("Indexes larger than 4 GB can't be created due to use of 4 byte offsets");
                  out.seek(listingLoc);
                  out.writeInt((int) loc);
                  listingLoc = out.getFilePointer();
                  out.seek(loc);
                  writeBinListing(out, sequenceDB, listing);
                  entryIndex++;
                  progress.addTaskPartDone();
                }
                listingView.close(); listingView = null;
              } finally {
                if (listingView != null) listingView.close();
              }
            }
            categoryView.close(); categoryView = null;

          } finally {
            if (categoryView != null) categoryView.close();
          }
          out.close(); out = null;
        } catch (IOException e) {
          logger.log(Level.SEVERE, "Error writing CSV index file", e);
          progress.setTask("Error writing CSV index file - check logs!");
          anyError = true;
        } catch (SQLException e) {
          logger.log(Level.SEVERE, "Error accessing sequence database", e);
          progress.setTask("Error accessing sequence database - check logs!");
          anyError = true;
        } finally {
          if (out != null) {
            try {
              out.close();
            } catch (IOException e) { /* ignore */ }
          }
        }
      } catch (ClassNotFoundException e) {
        logger.log(Level.SEVERE, "Error loading sequence database", e);
        progress.setTask("Error loading sequence database - check logs!");
        anyError = true;
      }
    } else {
      logger.log(Level.WARNING, "Unable to find sequence database");
      progress.setTask("Sequence database not found!");
    }
    if (anyError) {
      logger.log(Level.WARNING, "Errors occurred generating CSV for sequence databases");
    } else {
      logger.log(Level.INFO, "Successfully generated CSV for sequence databases");
    }
    progress.complete();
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

  private static File getBinDir(JSAPResult config) throws IOException {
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
      throw new FileNotFoundException("Can not find runnable fasta-get-markov program in path.");
    } else {
      File fastaGetMarkov = new File(bin_dir, "fasta-get-markov");
      if (!fastaGetMarkov.exists() || !fastaGetMarkov.canExecute()) {
        throw new FileNotFoundException("Can not find runnable fasta-get-markov program at location " + bin_dir);
      }
    }
    return bin_dir;
  }

  public static void main(String[] args) throws Exception {
    Properties setup = new Properties();
    setup.load(UpdateSequenceDB.class.getResourceAsStream("UpdateSequenceDB.properties"));

    List<String> ids = new ArrayList<String>();
    // now get a list of the downloader classes from the properties
    Pattern DL_CLASS_RE = Pattern.compile("^dl\\.([a-z0-9]+)\\.class$");
    for (String property : setup.stringPropertyNames()) {
      Matcher m = DL_CLASS_RE.matcher(property);
      if (m.matches()) ids.add(m.group(1));
    }
    Collections.sort(ids);

    List<String> updaters = new ArrayList<String>();
    List<Parameter> parameters = new ArrayList<Parameter>();

    for (String id : ids) {
      // add the class to the list of downloaders
      String qualifiedClass = setup.getProperty("dl." + id + ".class");
      updaters.add(qualifiedClass);
      // add an option to disable the downloader
      Switch aSwitch = new Switch(qualifiedClass).setLongFlag("no_" + id);
      String description = setup.getProperty("dl." + id + ".description", id);
      if (description != null) aSwitch.setHelp("Disable downloading " + description + ".");
      parameters.add(aSwitch);
    }

    // define some special parsers for files
    StringParser FILE_PARSER = FileStringParser.getParser().setMustBeFile(true);
    StringParser DIR_PARSER = FileStringParser.getParser().setMustBeDirectory(true);

    // add the always existing switches
    parameters.add(
      new FlaggedOption("updater").setStringParser(new ClassnameStringParser())
          .setLongFlag("updater").setShortFlag('u')
          .setAllowMultipleDeclarations(true)
          .setHelp("Specify the classname of a custom updater [experimental].")
    );
    parameters.add(
      new QualifiedSwitch("csv_dir").setStringParser(FILE_PARSER).
          setLongFlag("csv").setShortFlag('c').
          setHelp("Create a csv file and index file that lists all the databases to " +
              "enable backwards compatibility with older releases.")
    );
    parameters.add(
      new FlaggedOption("bin_dir").setStringParser(DIR_PARSER).
          setLongFlag("bin").setShortFlag('b').
          setHelp("Specify the path to the bin directory where the " +
              "fasta-get-markov tool can be located.")
    );
    parameters.add(
      new FlaggedOption("log_file").setStringParser(FILE_PARSER)
          .setLongFlag("log").setShortFlag('l')
          .setHelp("Specify the file that logging should be written to, " +
              "otherwise create a log file in db directory.")
    );
    parameters.add(
      new FlaggedOption("log_level").setStringParser(JSAP.INTEGER_PARSER)
          .setLongFlag("verbosity").setShortFlag('v').setDefault("3")
          .setHelp("Specify the logging level [1-8].")
    );
    parameters.add(
      new UnflaggedOption("db_dir").setStringParser(DIR_PARSER).setRequired(true)
          .setHelp("Specify the directory containing the databases.")
    );

    SimpleJSAP jsap = new SimpleJSAP(
      "update-sequence-db",
      "Update sequence databases; optionally remove old databases.",
      parameters.toArray(new Parameter[parameters.size()])
    );
    JSAPResult config = jsap.parse(args);
    if (jsap.messagePrinted()) {
      System.exit(1);
    }

    // remove any disabled updaters
    Iterator<String> iter = updaters.iterator();
    while (iter.hasNext()) if (config.getBoolean(iter.next())) iter.remove();
    // add any additional updaters
    updaters.addAll(Arrays.asList(config.getStringArray("updater")));

    // determine bin dir
    File bin_dir;
    try {
      bin_dir = getBinDir(config);
    } catch (FileNotFoundException e) {
      System.err.println(e.getMessage());
      System.exit(1);
      return; // make compiler happy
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

    // setup the interactive status
    MultiSourceStatus status = new MultiSourceStatus(250, 5000, 500);
    try {
      update(status, bin_dir, db_dir, updaters);

      if (config.getBoolean("csv_dir")) {
        File csv_dir = config.getFile("csv_dir", db_dir);
        generateCSV(status, db_dir, new File(csv_dir, "fasta_db.csv"));
        generateCSVIndex(status, db_dir, new File(csv_dir, "fasta_db.index"));
      }
      status.addStatusSource("Done").done();
    } finally {
      status.shutdownAndWait();
      System.out.println();
    }
  }

  /**
   * Parses a class name to ensure that the class exists.
   */
  public static class ClassnameStringParser extends StringParser {
    @Override
    public Object parse(String s) throws ParseException {
      try {
        Class.forName(s);
      } catch (ClassNotFoundException e) {
        throw new ParseException("Could not find custom updater class: " + s);
      }
      return null;  // generated code
    }
  }
}
