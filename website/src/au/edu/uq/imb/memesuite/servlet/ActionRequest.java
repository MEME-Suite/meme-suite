package au.edu.uq.imb.memesuite.servlet;

import au.edu.uq.imb.memesuite.data.MemeSuiteProperties;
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
import java.io.*;
import java.text.DateFormat;
import java.text.FieldPosition;
import java.text.SimpleDateFormat;
import java.util.*;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import static au.edu.uq.imb.memesuite.servlet.ConfigurationLoader.CACHE_KEY;
import static au.edu.uq.imb.memesuite.servlet.ConfigurationLoader.CONFIG_KEY;


/**
 * Implementation of old meme_request.cgi script to maintain backwards
 * compatibility.
 */
public class ActionRequest extends HttpServlet {
  private static final int DEFAULT_BUFFER_SIZE = 10240; // 10KB.
  private MemeSuiteProperties msp;
  private HTMLTemplate tmplRequestRedirect;
  @Override
  public void init() throws ServletException {
    // load the common templates
    ServletContext context = this.getServletContext();
    msp = (MemeSuiteProperties)context.getAttribute(CONFIG_KEY);
    if (msp == null) throw new ServletException("Failed to get MEME Suite properties");
    HTMLTemplateCache cache = (HTMLTemplateCache)context.getAttribute(CACHE_KEY);
    tmplRequestRedirect = cache.loadAndCache("/WEB-INF/templates/request_redirect.tmpl");
  }

  protected void showParameters(String error, HttpServletRequest req, HttpServletResponse resp)
      throws ServletException, IOException {
    String stars = "*******************************************************************************";
    String dashes = "-------------------------------------------------------------------------------";
    resp.setContentType("text/plain");
    PrintWriter out = resp.getWriter();
    out.println(error);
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

  protected String logoFinePrint(String program, boolean ssc) {
    StringBuilder sb = new StringBuilder();
    sb.append(program);
    if (ssc) {
      sb.append(" (with SSC) ");
    } else {
      sb.append(" (no SSC) ");
    }
    DateFormat dateFormat = new SimpleDateFormat("dd.MM.yyyy HH:mm");
    sb.append(dateFormat.format(new Date()));
    return sb.toString();
  }

  private void copyToStdOut(InputStream in) throws IOException {
    byte[] buffer = new byte[100];
    int read;
    try {
      while ((read = in.read(buffer)) != -1) {
        System.out.write(buffer, 0, read);
      }
      in.close(); in = null;
    } finally {
      if (in != null) { try { in.close(); } catch (IOException e) { /* ignore */ } }
    }
  }

  protected void sendLogo(HttpServletResponse resp, String motif,
      String program, boolean ssc, boolean png, boolean rc,
      Double width, Double height) throws IOException, ServletException {
    File motifFile = null, imgFile = null;
    String imgType;
    try {
      // create input and output temporary files
      motifFile = File.createTempFile("motif_", ".meme");
      motifFile.deleteOnExit();
      imgFile = File.createTempFile("logo_", (png ? ".png" : ".eps"));
      imgFile.deleteOnExit();
      imgType = (png ? "image/png" : "application/postscript");
      // save the motif text to a temporary file
      BufferedWriter writer = null;
      try {
        writer = new BufferedWriter(new FileWriter(motifFile));
        writer.write(motif);
        writer.close(); writer = null;
      } finally {
        if (writer != null) { try { writer.close(); } catch (IOException e) { /* ignore */ } }
      }
      List<String> cmd = new ArrayList<String>();
      // get the full path to ceqlogo
      File ceqlogoPath = new File(msp.getBinDir(), "ceqlogo");
      // set program name
      cmd.add(ceqlogoPath.toString());
      // set descriptive fine text
      cmd.add("-d"); cmd.add(logoFinePrint(program, ssc));
      // enable error bars, enable SSC
      if (ssc) { cmd.add("-E"); cmd.add("-S");}
      // set the motif width
      if (width != null) { cmd.add("-w"); cmd.add(width.toString()); }
      // set the motif height
      if (height != null) { cmd.add("-h"); cmd.add(height.toString()); }
      // set the format
      if (png) { cmd.add("-f"); cmd.add("PNG"); }
      // set the input file
      cmd.add("-i1"); cmd.add(motifFile.toString());
      // enable reverse-complement mode
      if (rc) cmd.add("-r");
      // set the output file
      cmd.add("-o"); cmd.add(imgFile.toString());
      // run ceqlogo
      ProcessBuilder pb = new ProcessBuilder(cmd);
      pb.redirectErrorStream(true);
      Process ceqlogo = pb.start();
      // send standard output to console
      copyToStdOut(ceqlogo.getInputStream());
      // the program should have finished but wait anyway
      try {
        ceqlogo.waitFor();
      } catch (InterruptedException e) {
        throw new ServletException(e);
      }
      if (ceqlogo.exitValue() != 0) {
        throw new ServletException("Ceqlogo returned non-zero exit status");
      }
      resp.reset();
      resp.setBufferSize(DEFAULT_BUFFER_SIZE);
      resp.setContentType(imgType);
      resp.setHeader("Content-Length", String.valueOf(imgFile.length()));
      resp.setHeader("Content-Disposition", "attachment; filename=\"logo" +
          (png ? ".png" : ".eps") + "\"");
        // Prepare streams.
        BufferedInputStream input = null;
        BufferedOutputStream output = null;
        try {
          // Open streams.
          input = new BufferedInputStream(new FileInputStream(imgFile), DEFAULT_BUFFER_SIZE);
          output = new BufferedOutputStream(resp.getOutputStream(), DEFAULT_BUFFER_SIZE);

          // Write file contents to response.
          byte[] buffer = new byte[DEFAULT_BUFFER_SIZE];
          int length;
          while ((length = input.read(buffer)) > 0) {
              output.write(buffer, 0, length);
          }
          output.close(); output = null;
          input.close(); input = null;
        } finally {
          if (output != null) {
            try {
              output.close();
            } catch (IOException e) { /* ignore */ }
          }
          if (input != null) {
            try {
              input.close();
            } catch (IOException e) { /* ignore */ }
          }
        }
    } finally {
      if (motifFile != null) motifFile.delete();
      if (imgFile != null) imgFile.delete();
    }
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
      sendLogo(resp, motifs, "MEME", false, true, false, null, null);
    } else {
      showParameters("Program not recognised", req, resp);
    }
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
}
