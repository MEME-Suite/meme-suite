package au.edu.uq.imb.memesuite.servlet;

import au.edu.uq.imb.memesuite.servlet.util.WebUtils;
import au.edu.uq.imb.memesuite.template.HTMLSub;
import au.edu.uq.imb.memesuite.template.HTMLTemplate;
import au.edu.uq.imb.memesuite.template.HTMLTemplateCache;

import javax.servlet.ServletConfig;
import javax.servlet.ServletContext;
import javax.servlet.ServletException;
import javax.servlet.http.HttpServlet;
import javax.servlet.http.HttpServletRequest;
import javax.servlet.http.HttpServletResponse;
import java.io.IOException;
import java.io.PrintWriter;
import java.util.ArrayList;
import java.util.Enumeration;
import java.util.List;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import static au.edu.uq.imb.memesuite.servlet.ConfigurationLoader.CACHE_KEY;


/**
 * Implementation of old meme_request.cgi script to maintain backwards
 * compatibility.
 */
public class ActionRequest extends HttpServlet {
  private HTMLTemplate tmplRequestRedirect;
  @Override
  public void init() throws ServletException {
    // load the common templates
    ServletContext context = this.getServletContext();
    HTMLTemplateCache cache = (HTMLTemplateCache)context.getAttribute(CACHE_KEY);
    tmplRequestRedirect = cache.loadAndCache("/WEB-INF/templates/request_redirect.tmpl");
  }

  @Override
  protected void doPost(HttpServletRequest req,
      HttpServletResponse resp) throws ServletException, IOException {
    dispatchRequest(req, resp);
  }

  @Override
  protected void doGet(HttpServletRequest req,
      HttpServletResponse resp) throws ServletException, IOException {
    dispatchRequest(req, resp);
  }

  protected void appendMotif(HttpServletRequest req, int motifIndex, StringBuilder builder) {
    String name = req.getParameter("motifname" + motifIndex);
    String pspm = req.getParameter("pspm" + motifIndex);
    String pssm = req.getParameter("pssm" + motifIndex);
    builder.append("MOTIF ");
    if (name != null) { // MEME does not specify the name
      builder.append(name);
      builder.append(" DREME\n");
    } else { // So this must be MEME
      builder.append(motifIndex);
      builder.append(" MEME\n");
    }
    if (pspm != null) {
      builder.append(pspm);
      builder.append("\n");
    }
    if (pssm != null) {
      builder.append(pssm);
      builder.append("\n");
    }
  }

  protected String generateMotifs(HttpServletRequest req, String motif) throws ServletException, IOException {
    String alphabet = WebUtils.paramChoice(req, "alphabet", "ACGT", "ACDEFGHIKLMNPQRSTVWY");
    String strands = WebUtils.paramChoice(req, "strands", "+ -", "+", "both", "single", "none");
    String source = req.getParameter("bgsrc");
    String bg = WebUtils.paramRequire(req, "bgfreq");
    StringBuilder builder = new StringBuilder();
    builder.append("\nMEME version 4\n\n");
    builder.append("ALPHABET= ");
    builder.append(alphabet);
    builder.append("\n\n");
    if (alphabet.equals("ACGT")) {
      if (strands.equals("both") || strands.equals("+ -")) {
        builder.append("strands: + -\n\n");
      } else {
        builder.append("strands: +\n\n");
      }
    }
    builder.append("Background letter frequencies (from ");
    if (source != null) builder.append(source);
    builder.append("):\n");
    builder.append(bg);
    builder.append("\n\n");
    if (motif.equals("all")) {
      int nmotifs;
      try {
        nmotifs = Integer.parseInt(req.getParameter("nmotifs"), 10);
      } catch (NumberFormatException e) {
        throw new ServletException("Parameter nmotifs was not integer", e);
      } catch (NullPointerException e) {
        throw new ServletException("Parameter nmotifs was not set", e);
      }
      for (int i = 1; i <= nmotifs; i++) {
        appendMotif(req, i, builder);
      }
    } else {
      int motifIndex;
      try {
        motifIndex = Integer.parseInt(motif);
      } catch (NumberFormatException e) {
        throw new ServletException("Selected motif index was not an integer.", e);
      }
      appendMotif(req, motifIndex, builder);
    }
    return builder.toString();
  }

  protected void sendRequestRedirect(HttpServletResponse resp, String tool, String motifs) throws IOException {
    HTMLTemplate parameter = tmplRequestRedirect.getSubtemplate("parameter");
    HTMLSub out = tmplRequestRedirect.toSub();
    out.set("tool", tool);
    List<HTMLSub> parameters = new ArrayList<HTMLSub>();
    parameters.add(parameter.toSub().set("name", "embed_motifs").
        set("value", WebUtils.escapeHTML(motifs)));
    out.set("parameter", parameters);
    resp.setContentType("text/html");
    out.output(resp.getWriter());
  }

  protected void dispatchRequest(HttpServletRequest req, HttpServletResponse resp) throws ServletException, IOException {
    String program = req.getParameter("program");
    String whichMotif = req.getParameter("motif");
    if (program == null || whichMotif == null) {
      // search for the program name and action from the name of the submit button
      // as in old MEME output.
      Pattern buttonNameRe = Pattern.compile("^do_(MAST|FIMO|GOMO|BLOCKS|TOMTOM|LOGO)_(all|\\d+)$");
      Enumeration<String> paramNames = req.getParameterNames();
      while (paramNames.hasMoreElements()) {
        String paramName = paramNames.nextElement();
        Matcher matcher = buttonNameRe.matcher(paramName);
        if (matcher.matches()) {
          program = matcher.group(1);
          whichMotif = matcher.group(2);
          break;
        }
      }
      if (program == null || whichMotif == null) {
        showParameters("Unable to determine program and motif selection", req, resp);
        return;
      }
    }
    String motifs =  generateMotifs(req, whichMotif);
    if (program.equals("MAST")) {
      sendRequestRedirect(resp, "mast", motifs);
    } else if (program.equals("FIMO")) {
      sendRequestRedirect(resp, "fimo", motifs);
    } else if (program.equals("GOMO")) {
      sendRequestRedirect(resp, "gomo", motifs);
    } else if (program.equals("TOMTOM")) {
      sendRequestRedirect(resp, "tomtom", motifs);
    } else if (program.equals("SPAMO")) {
      sendRequestRedirect(resp, "spamo", motifs);
    } else if (program.equals("BLOCKS")) {
      showParameters("Submitting to Blocks is not implemented!", req, resp);
    } else if (program.equals("LOGO")) {
      showParameters("Generating motif logos is not implemented!", req, resp);
    } else {
      showParameters("Program not recognised", req, resp);
    }
  }

  protected void showParameters(String error, HttpServletRequest req, HttpServletResponse resp)
      throws ServletException, IOException {
    String stars = "*******************************************************************************";
    String dashes = "-------------------------------------------------------------------------------";
    resp.setContentType("text/plain");
    PrintWriter out = resp.getWriter();
    out.println("Got the following parameters:");
    Enumeration<String> paramNames = req.getParameterNames();
    while (paramNames.hasMoreElements()) {
      String paramName = paramNames.nextElement();
      String[] paramValues = req.getParameterValues(paramName);
      out.println(stars);
      out.println(paramName);
      for (int i = 0; i < paramValues.length; i++) {
        out.println(dashes);
        out.println(paramValues[i]);
      }
    }
    out.println(stars);
  }
}
