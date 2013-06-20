package au.edu.uq.imb.memesuite.servlet;

import au.edu.uq.imb.memesuite.template.HTMLTemplateCache;

import javax.servlet.ServletContextListener;
import javax.servlet.ServletContextEvent;
import javax.servlet.ServletContext;

public class ConfigurationLoader implements ServletContextListener {

  public void contextInitialized(ServletContextEvent sce) {
    ServletContext context = sce.getServletContext();
    HTMLTemplateCache cache = new HTMLTemplateCache(context);
    context.setAttribute("au.edu.uq.imb.memesuite.cache", cache);
  }

  public void contextDestroyed(ServletContextEvent sce) {
    HTMLTemplateCache cache = (HTMLTemplateCache)sce.getServletContext().getAttribute("au.edu.uq.imb.memesuite.cache");
    cache.clear();
  }
}
