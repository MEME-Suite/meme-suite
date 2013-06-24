package au.edu.uq.imb.memesuite.servlet;

import au.edu.uq.imb.memesuite.db.MotifDBList;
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
    MotifDBList motifDB = null;
    String etc_path = config.getProperty("etc.dir");
    String db_path = config.getProperty("db.dir");
    if (etc_path == null || db_path == null) {
      logger.log(Level.SEVERE, "Unable to find expected keys (etc.dir, db.dir) in configuration.");
      return null;
    }
    File db_dir = new File(db_path);
    File etc_dir = new File(etc_path);
    File motifs_dir = new File(db_dir, "motif_databases");
    // locations that the csv file could be, in order of preference
    File motif_csv1 = new File(motifs_dir, "motif_db.csv");
    File motif_csv2 = new File(db_dir, "motif_db.csv");
    File motif_csv3 = new File(etc_dir, "motif_db.csv");
    File[] csv_locations = new File[]{motif_csv1, motif_csv2, motif_csv3};
    try {
      motifDB = MotifDBList.load(csv_locations, motifs_dir, 1l, TimeUnit.MINUTES);
    } catch (IOException e) {
      logger.log(Level.SEVERE, "Error loading motif database", e);
    } catch (ClassNotFoundException e) {
      logger.log(Level.SEVERE, "Error loading motif database", e);
    } catch (SQLException e) {
      logger.log(Level.SEVERE, "Error loading motif database", e);
    }
    return motifDB;
  }

  private HTMLTemplateCache getTemplateCache(ServletContext context) {
    return new HTMLTemplateCache(context);
  }

  public void contextInitialized(ServletContextEvent sce) {
    Properties config = loadConfig();
    ServletContext context = sce.getServletContext();
    context.setAttribute("au.edu.uq.imb.memesuite.cache", getTemplateCache(context));
    context.setAttribute("au.edu.uq.imb.memesuite.motifdb", getMotifDB(config));
  }

  public void contextDestroyed(ServletContextEvent sce) {
    HTMLTemplateCache cache = (HTMLTemplateCache)sce.getServletContext().
        getAttribute("au.edu.uq.imb.memesuite.cache");
    cache.clear();
  }
}
