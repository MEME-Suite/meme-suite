package au.edu.uq.imb.memesuite.servlet;

import au.edu.uq.imb.memesuite.data.MemeSuiteProperties;
import au.edu.uq.imb.memesuite.servlet.util.WebUtils;
import au.edu.uq.imb.memesuite.template.HTMLSub;
import au.edu.uq.imb.memesuite.template.HTMLTemplate;
import au.edu.uq.imb.memesuite.template.HTMLTemplateCache;

import edu.sdsc.nbcr.opal.AppServicePortType;
import edu.sdsc.nbcr.opal.StatusOutputType;
import org.apache.axis.types.URI;

import javax.servlet.ServletContext;
import javax.servlet.ServletException;
import javax.servlet.http.HttpServlet;
import javax.servlet.http.HttpServletRequest;
import javax.servlet.http.HttpServletResponse;
import java.io.IOException;
import java.net.HttpURLConnection;
import java.net.MalformedURLException;
import java.net.URL;
import java.net.URLConnection;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Displays the status of a job
 */
public class JobStatus extends HttpServlet {
  private HTMLTemplate tmplStatus;
  private MemeSuiteProperties msp;

  private static Logger logger = Logger.getLogger("au.edu.uq.imb.memesuite.web.status");

  @Override
  public void init() throws ServletException {
    ServletContext context = this.getServletContext();
    msp = (MemeSuiteProperties)context.getAttribute("au.edu.uq.imb.memesuite.config");
    if (msp == null) throw new ServletException("Failed to get MEME Suite properties");
    HTMLTemplateCache cache = (HTMLTemplateCache)context.getAttribute("au.edu.uq.imb.memesuite.cache");
    tmplStatus = cache.loadAndCache("/WEB-INF/templates/status.tmpl");
  }

  protected static boolean urlExists(String url) {
    logger.log(Level.INFO, "Checking URL \"" + url + "\"");
    url = url.replaceFirst("https", "http");
    try {
      URLConnection connection = new URL(url).openConnection();
      if (connection instanceof HttpURLConnection) {
        HttpURLConnection http = (HttpURLConnection)connection;
        http.setRequestMethod("HEAD");
        int responseCode = http.getResponseCode();
        logger.log(Level.INFO, "Got response code " + responseCode + " for URL \"" + url + "\"");
        return responseCode == 200;
      } else {
        logger.log(Level.WARNING, "Unable to cast URLConnection to HttpURLConnection!");
        return false;
      }
    } catch (IOException e) {
      logger.log(Level.WARNING, "Failed to check URL \"" + url + "\"", e);
      return false;
    }
  }

  @Override
  protected void doGet(HttpServletRequest req, HttpServletResponse resp) throws ServletException, IOException {
    HTMLSub page = this.tmplStatus.toSub();
    String serviceName = req.getParameter("service");
    String jobId = req.getParameter("id");
    if (serviceName != null && jobId != null) {
      AppServicePortType app = WebUtils.getOpal(msp, serviceName);
      StatusOutputType status = app.queryStatus(jobId);
      String baseURL = status.getBaseURL().toString();
      String fullURL = baseURL + (baseURL.endsWith("/") ? "" : "/") + "index.html";
      page.set("service_name", serviceName);
      page.set("job_id", jobId);
      page.set("status_message", status.getMessage());
      page.set("status_code", status.getCode());
      if (urlExists(fullURL)) {
        page.getSub("preview").set("url", fullURL);
      } else {
        page.empty("preview");
      }
    } else {
      page.set("status_code", -1);
      page.empty("preview");
    }
    resp.setContentType("text/html");
    page.output(resp.getWriter());
  }
}
