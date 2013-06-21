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

public class ConfigurationLoader implements ServletContextListener {

  public void contextInitialized(ServletContextEvent sce) {
    // load the properties file
    Properties config = new Properties();
    try {
      config.load(Thread.currentThread().getContextClassLoader().
          getResourceAsStream("MemeSuite.properties"));
    } catch (IOException e) {
      //TODO log
    } catch (IllegalArgumentException e) {
      //TODO log
    }
    ServletContext context = sce.getServletContext();
    HTMLTemplateCache cache = new HTMLTemplateCache(context);
    context.setAttribute("au.edu.uq.imb.memesuite.cache", cache);
    try {
      MotifDBList motifDB = MotifDBList.load(new File[]{new File("")}, new File(""), 1l, TimeUnit.MINUTES);
      context.setAttribute("au.edu.uq.imb.memesuite.motifdb", motifDB);
    } catch (IOException e) {
      //TODO log
    } catch (ClassNotFoundException e) {
      //TODO log
    } catch (SQLException e) {
      //TODO log
    }
  }

  public void contextDestroyed(ServletContextEvent sce) {
    HTMLTemplateCache cache = (HTMLTemplateCache)sce.getServletContext().getAttribute("au.edu.uq.imb.memesuite.cache");
    cache.clear();
  }
}
