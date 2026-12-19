package au.edu.uq.imb.memesuite.servlet;

import au.edu.uq.imb.memesuite.data.MemeSuiteProperties;

import javax.servlet.ServletContext;
import javax.servlet.ServletException;
import javax.servlet.http.HttpServlet;
import javax.servlet.http.HttpServletRequest;
import javax.servlet.http.HttpServletResponse;
import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.io.OutputStream;
import java.nio.file.Files;

import static au.edu.uq.imb.memesuite.servlet.ConfigurationLoader.CONFIG_KEY;

/**
 * Serves the files a job produces in its own working directory (its generated
 * index.html and anything it links to), now that job submission runs
 * in-process instead of being served by Opal's own Tomcat.
 */
public class JobOutput extends HttpServlet {
  private MemeSuiteProperties msp;

  @Override
  public void init() throws ServletException {
    ServletContext context = getServletContext();
    msp = (MemeSuiteProperties) context.getAttribute(CONFIG_KEY);
    if (msp == null) throw new ServletException("Failed to get MEME Suite properties");
  }

  @Override
  protected void doGet(HttpServletRequest req, HttpServletResponse resp) throws IOException {
    String pathInfo = req.getPathInfo(); // "/<jobId>/<relative path...>"
    if (pathInfo == null || pathInfo.equals("/")) {
      resp.sendError(HttpServletResponse.SC_NOT_FOUND);
      return;
    }
    File jobsDir = msp.getJobsDir().getCanonicalFile();
    File requested = new File(jobsDir, pathInfo).getCanonicalFile();
    if (!requested.getPath().startsWith(jobsDir.getPath() + File.separator) || !requested.isFile()) {
      resp.sendError(HttpServletResponse.SC_NOT_FOUND);
      return;
    }
    String mimeType = getServletContext().getMimeType(requested.getName());
    resp.setContentType(mimeType != null ? mimeType : "application/octet-stream");
    resp.setHeader("Content-Length", Long.toString(requested.length()));
    try (InputStream in = Files.newInputStream(requested.toPath());
         OutputStream out = resp.getOutputStream()) {
      in.transferTo(out);
    }
  }
}
