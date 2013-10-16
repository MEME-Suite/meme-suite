package au.edu.uq.imb.memesuite.servlet;

import au.edu.uq.imb.memesuite.data.MemeSuiteProperties;
import au.edu.uq.imb.memesuite.servlet.util.WebUtils;
import au.edu.uq.imb.memesuite.template.HTMLSub;
import au.edu.uq.imb.memesuite.template.HTMLTemplate;
import au.edu.uq.imb.memesuite.template.HTMLTemplateCache;

import edu.sdsc.nbcr.opal.AppServicePortType;
import edu.sdsc.nbcr.opal.StatusOutputType;
import org.globus.gram.GramJob;

import javax.servlet.ServletContext;
import javax.servlet.ServletException;
import javax.servlet.http.HttpServlet;
import javax.servlet.http.HttpServletRequest;
import javax.servlet.http.HttpServletResponse;
import java.io.IOException;
import java.net.HttpURLConnection;
import java.net.URL;
import java.net.URLConnection;
import java.rmi.RemoteException;
import java.util.Map;
import java.util.TreeMap;
import java.util.logging.Level;
import java.util.logging.Logger;

import static au.edu.uq.imb.memesuite.servlet.ConfigurationLoader.CONFIG_KEY;
import static au.edu.uq.imb.memesuite.servlet.ConfigurationLoader.CACHE_KEY;

/**
 * Displays the status of a job
 */
public class JobStatus extends HttpServlet {
  private HTMLTemplate tmplStatus;
  private MemeSuiteProperties msp;
  private Map<String, HTMLTemplate> reports;

  private static Logger logger = Logger.getLogger("au.edu.uq.imb.memesuite.web.status");

  @Override
  public void init() throws ServletException {
    ServletContext context = this.getServletContext();
    msp = (MemeSuiteProperties)context.getAttribute(CONFIG_KEY);
    if (msp == null) throw new ServletException("Failed to get MEME Suite properties");
    HTMLTemplateCache cache = (HTMLTemplateCache)context.getAttribute(CACHE_KEY);
    tmplStatus = cache.loadAndCache("/WEB-INF/templates/status.tmpl");
    reports = new TreeMap<String, HTMLTemplate>();
    reports.put("AME", cache.loadAndCache("/WEB-INF/templates/ame_verify.tmpl"));
    reports.put("CENTRIMO", cache.loadAndCache("/WEB-INF/templates/centrimo_verify.tmpl"));
    reports.put("DREME", cache.loadAndCache("/WEB-INF/templates/dreme_verify.tmpl"));
    reports.put("FIMO", cache.loadAndCache("/WEB-INF/templates/fimo_verify.tmpl"));
    reports.put("GLAM2", cache.loadAndCache("/WEB-INF/templates/glam2_verify.tmpl"));
    reports.put("GLAM2SCAN", cache.loadAndCache("/WEB-INF/templates/glam2scan_verify.tmpl"));
    reports.put("GOMO", cache.loadAndCache("/WEB-INF/templates/gomo_verify.tmpl"));
    reports.put("MAST", cache.loadAndCache("/WEB-INF/templates/mast_verify.tmpl"));
    reports.put("MCAST", cache.loadAndCache("/WEB-INF/templates/mcast_verify.tmpl"));
    reports.put("MEME", cache.loadAndCache("/WEB-INF/templates/meme_verify.tmpl"));
    reports.put("MEMECHIP", cache.loadAndCache("/WEB-INF/templates/meme-chip_verify.tmpl"));
    reports.put("SPAMO", cache.loadAndCache("/WEB-INF/templates/spamo_verify.tmpl"));
    reports.put("TOMTOM", cache.loadAndCache("/WEB-INF/templates/tomtom_verify.tmpl"));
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
    // info is not needed client side, so empty
    page.empty("info");
    // look up parameters
    String serviceName = req.getParameter("service");
    String jobId = req.getParameter("id");
    // try to get info for service
    HTMLTemplate serviceInfo = reports.get(serviceName);
    if (serviceInfo != null) {
      // Yay, I've heard about this service!
      // input report information
      page.set("report", serviceInfo.getSubtemplate("message"));
      // setup page header
      page.empty("suite_header");
      page.getSub("program_header").
          set("title", serviceInfo.getSubtemplate("title")).
          set("subtitle", serviceInfo.getSubtemplate("subtitle")).
          set("logo", serviceInfo.getSubtemplate("logo")).
          set("alt", serviceInfo.getSubtemplate("alt"));
      page.set("service", serviceName);

      // see if we can discover information about the job
      StatusOutputType status = null;
      if (jobId != null) {
        try {
          AppServicePortType app = WebUtils.getOpal(msp, serviceName);
          status = app.queryStatus(jobId);
        } catch (RemoteException e) { /* ignore */  }
      }
      if (status != null) {
        // Yay, I know about this job!
        page.set("id", jobId);
        // determine the path to the index
        String baseURL = status.getBaseURL().toString();
        String fullURL = baseURL + (baseURL.endsWith("/") ? "" : "/") + "index.html";
        // check to see if we need to refresh the page
        if (status.getCode() == GramJob.STATUS_DONE ||
            status.getCode() == GramJob.STATUS_FAILED) {
          // don't refresh
          page.empty("refresh");
        } else {
          // refresh every 20 seconds
          page.getSub("refresh").set("service", serviceName).set("id", jobId).
              set("time", 20);
        }
        // set the message to display
        HTMLSub message;
        switch (status.getCode()) {
          case GramJob.STATUS_UNSUBMITTED:
          case GramJob.STATUS_PENDING:
          case GramJob.STATUS_STAGE_IN:
            message = tmplStatus.getSubtemplate("info").
                getSubtemplate("pending").toSub();
            break;
          case GramJob.STATUS_ACTIVE:
          case GramJob.STATUS_STAGE_OUT:
            message = tmplStatus.getSubtemplate("info").
                getSubtemplate("active").toSub();
            break;
          case GramJob.STATUS_SUSPENDED:
            message = tmplStatus.getSubtemplate("info").
                getSubtemplate("suspended").toSub();
            break;
          case GramJob.STATUS_FAILED:
            message = tmplStatus.getSubtemplate("info").
                getSubtemplate("failed").toSub();
            break;
          case GramJob.STATUS_DONE:
            message = tmplStatus.getSubtemplate("info").
                getSubtemplate("done").toSub();
            break;
          default:
            message = tmplStatus.getSubtemplate("info").
                getSubtemplate("unknown").toSub();
        }
        if (message.contains("title")) {
          message.set("title", serviceInfo.getSubtemplate("title"));
        }
        page.set("message", message);
        // tell the javascript what the status code was
        page.set("code", status.getCode());
        // display the output index if it has been created
        if (urlExists(fullURL)) {
          page.getSub("preview").set("url", fullURL);
        } else {
          page.empty("preview");
          page.set("expanded", "expanded");
        }
      } else {
        // don't know about this job!
        page.empty("refresh");
        page.set("message",
            tmplStatus.getSubtemplate("info").getSubtemplate("expired"));
        page.set("code", -1);
        page.empty("preview");
      }
    } else {
      // don't know about this service!
      page.set("code", -1);
      page.set("report", "{}");
      page.empty("program_header");
      page.empty("refresh");
      page.set("message",
          tmplStatus.getSubtemplate("info").getSubtemplate("expired"));
      page.empty("preview");
    }
    resp.setContentType("text/html");
    page.output(resp.getWriter());
  }
}
