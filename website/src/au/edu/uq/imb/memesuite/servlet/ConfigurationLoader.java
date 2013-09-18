package au.edu.uq.imb.memesuite.servlet;

import au.edu.uq.imb.memesuite.data.MemeSuiteProperties;
import au.edu.uq.imb.memesuite.db.GomoDBList;
import au.edu.uq.imb.memesuite.db.MotifDBList;
import au.edu.uq.imb.memesuite.db.SequenceDBList;
import au.edu.uq.imb.memesuite.template.HTMLTemplateCache;

import javax.servlet.ServletContextListener;
import javax.servlet.ServletContextEvent;
import javax.servlet.ServletContext;
import javax.servlet.ServletException;
import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.sql.SQLException;
import java.util.Properties;
import java.util.concurrent.TimeUnit;
import java.util.logging.Level;
import java.util.logging.Logger;
import java.util.prefs.BackingStoreException;

public class ConfigurationLoader implements ServletContextListener {

  private static Logger logger = Logger.getLogger("au.edu.uq.imb.memesuite.web");

  private Properties loadConfig() {
    // load the properties file
    Properties config = new Properties();
    try {
      config.load(Thread.currentThread().getContextClassLoader().
          getResourceAsStream("MemeSuite.properties"));
    } catch (IOException e) {
      logger.log(Level.SEVERE, "Unable to load configuration properties", e);
    } catch (IllegalArgumentException e) {
      logger.log(Level.SEVERE, "Unable to load configuration properties", e);
    }
    return config;
  }

  private MotifDBList getMotifDB(Properties config) {
    logger.log(Level.INFO, "Getting motif databases");
    MotifDBList motifDB = null;
    String etcPath = config.getProperty("etc.dir");
    String dbPath = config.getProperty("db.dir");
    if (etcPath == null || dbPath == null) {
      logger.log(Level.SEVERE, "Unable to find expected keys (etc.dir, db.dir) in configuration.");
      return null;
    }
    File motifsDir = new File(dbPath, "motif_databases");
    // locations that the csv file could be, in order of preference
    File[] csvLocations = new File[]{new File(motifsDir, "motif_db.csv"),
        new File(dbPath, "motif_db.csv"), new File(etcPath, "motif_db.csv")};
    try {
      for (File csv : csvLocations) {
        if (csv.exists()) {
          motifDB = new MotifDBList(csv, motifsDir);
          break;
        }
      }
    } catch (IOException e) {
      logger.log(Level.SEVERE, "Error loading motif database", e);
    } catch (ClassNotFoundException e) {
      logger.log(Level.SEVERE, "Error loading motif database", e);
    } catch (SQLException e) {
      logger.log(Level.SEVERE, "Error loading motif database", e);
    }
    return motifDB;
  }

  private SequenceDBList getSequenceDB(Properties config) {
    logger.log(Level.INFO, "Getting sequence databases");
    SequenceDBList sequenceDB = null;
    String db_path = config.getProperty("db.dir");
    if (db_path == null) {
      logger.log(Level.SEVERE, "Unable to find expected keys (db.dir) in configuration.");
      return null;
    }
    File db_dir = new File(db_path);
    File sequencesDir = new File(db_dir, "fasta_databases");
    File db;
    if (sequencesDir.exists() && sequencesDir.isDirectory()) {
      db = new File(sequencesDir, "fasta_db.sqlite");
    } else {
      db = new File(db_dir, "fasta_db.sqlite");
    }
    if (db.exists() && db.isFile()) {
      try {
        logger.log(Level.INFO, "Loading sequence databases from \"" + db + "\"");
        sequenceDB = new SequenceDBList(db);
      } catch (ClassNotFoundException e) {
        logger.log(Level.SEVERE, "Error loading sequence database", e);
      }
    } else {
      logger.log(Level.WARNING, "Unable to find sequence database");
    }
    return sequenceDB;
  }

  private GomoDBList getGomoDB(Properties config) {
    logger.log(Level.INFO, "Getting gomo databases");
    GomoDBList gomoDB = null;
    String etcPath = config.getProperty("etc.dir");
    String dbPath = config.getProperty("db.dir");
    if (etcPath == null || dbPath == null) {
      logger.log(Level.SEVERE, "Unable to find expected keys (etc.dir, db.dir) in configuration.");
      return null;
    }
    File gomoDir = new File(dbPath, "gomo_databases");
    // locations that the csv file could be, in order of preference
    File[] csvLocations = new File[]{new File(gomoDir, "gomo_db.csv"),
        new File(dbPath, "gomo_db.csv"), new File(etcPath, "gomo_db.csv")};
    try {
      for (File csv : csvLocations) {
        if (csv.exists()) {
          gomoDB = new GomoDBList(csv);
          break;
        }
      }
    } catch (Exception e) { // ClassNotFoundException, IOException, SQLException
      logger.log(Level.SEVERE, "Error loading gomo database", e);
    }
    return gomoDB;
  }

  private HTMLTemplateCache getTemplateCache(ServletContext context) {
    return new HTMLTemplateCache(context);
  }

  private MemeSuiteProperties getMemeSuiteProperties() {
    try {
      return new MemeSuiteProperties();
    } catch (BackingStoreException e) {
      logger.log(Level.SEVERE, "Error loading configuration properties!", e);
      return null;
    }
  }

  public void contextInitialized(ServletContextEvent sce) {
    Properties config = loadConfig();
    ServletContext context = sce.getServletContext();
    context.setAttribute("au.edu.uq.imb.memesuite.config", getMemeSuiteProperties());
    context.setAttribute("au.edu.uq.imb.memesuite.cache", getTemplateCache(context));
    context.setAttribute("au.edu.uq.imb.memesuite.motifdb", getMotifDB(config));
    context.setAttribute("au.edu.uq.imb.memesuite.sequencedb", getSequenceDB(config));
    context.setAttribute("au.edu.uq.imb.memesuite.gomodb", getGomoDB(config));
  }

  public void contextDestroyed(ServletContextEvent sce) {
    HTMLTemplateCache cache = (HTMLTemplateCache)sce.getServletContext().
        getAttribute("au.edu.uq.imb.memesuite.cache");
    cache.clear();
  }
}
