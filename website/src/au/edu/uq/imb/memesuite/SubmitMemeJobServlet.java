package au.edu.uq.imb.memesuite;

import java.io.*;
import java.net.MalformedURLException;
import java.net.URL;
import java.text.ParseException;
import java.util.*;

import javax.servlet.*;
import javax.servlet.http.*;

import static au.edu.uq.imb.memesuite.WebUtils.*;

public class SubmitMemeJobServlet extends SubmitJobServlet {
  private HTMLTemplate tmplMain;
  private HTMLTemplate tmplFoot;
  private HTMLTemplate tmplVerify;
  private HTMLTemplate tmplVerify2;

  public SubmitMemeJobServlet() {
    super("MEME");
  }

  @Override
  public void init() throws ServletException {
    super.init();
    // load the template
    try {
      this.tmplMain = HTMLTemplate.load(this.getServletContext().getResourceAsStream(
            "/WEB-INF/templates/meme.tmpl"));
      this.tmplFoot = HTMLTemplate.load(this.getServletContext().getResourceAsStream(
            "/WEB-INF/templates/footer.tmpl"));
      this.tmplVerify = HTMLTemplate.load(this.getServletContext().getResourceAsStream(
            "/WEB-INF/templates/meme_verify.tmpl"));
      this.tmplVerify2 = HTMLTemplate.load(this.getServletContext().getResourceAsStream(
            "/WEB-INF/templates/verify.tmpl"));
    } catch (IOException e) {
      throw new ServletException("Unable to read template file", e);
    } catch (ParseException e) {
      throw new ServletException("Template file contains errors.", e);
    }
  }

  private void displayForm(HttpServletResponse response) throws IOException {
    HTMLSub foot = this.tmplFoot.toSub();
    foot.set("version", this.version);
    foot.set("help_email", this.devContact);
    HTMLSub main = this.tmplMain.toSub();
    main.set("version", this.version);
    main.set("footer", foot);
    response.setContentType("text/html");
    main.output(response.getWriter());
  }

  private MemeJob checkParameters(FeedbackHandler feedback,
      HttpServletRequest request) throws IOException, ServletException {
    // setup default file names
    FileCoord namer = new FileCoord();
    FileCoord.Name posSeqName = namer.createName("sequences.fa");
    FileCoord.Name negSeqName = namer.createName("control_sequences.fa");
    FileCoord.Name bfileName = namer.createName("background.bkg");
    // create the job data
    MemeJob data = new MemeJob();
    boolean error = true;
    try {
      // get the input sequences
      data.posSeq = paramSequences(feedback, "sequences", request,
          "use_pasted", "pasted_sequences", "sequences", posSeqName);
      if (data.posSeq == null) {
      }
      // get the discriminative sequences
      if (paramBool(request, "discr")) {
        data.negSeq = paramSequences(feedback, "control sequences",
            request, "use_discr_pasted", "discr_pasted_sequences",
            "discr_sequences", negSeqName);
      }
      // get the site distribution mode
      data.mode = paramChoice(request, "dist", "zoops", "oops", "anr");
      // get the number of motifs
      data.nMotifs = paramInteger(feedback, "maximum motifs",
          request, "nmotifs", 1l, null, 3l);
      // get the minimum motif width
      data.minWidth = paramInteger(feedback, "minimum width",
          request, "minw", 2l, 300l, 6l);
      // get the maximum motif width
      data.maxWidth = paramInteger(feedback, "maximum width",
          request, "maxw", 2l, 300l, 50l);
      // check min width is smaller than max width
      if (data.minWidth > data.maxWidth) {
        feedback.whine("The minimum width (" + data.minWidth + ") must be " +
            "less than or equal to the maximum motif width (" + data.maxWidth +
            ").");
      }
      // get the description
      data.description = paramRequire(request, "description");
      if (data.description.matches("^\\s*$")) {
        // only whitespace, no point in including it
        data.description = null;
      }
      // check for optional site bounds
      if (!data.mode.equals("oops")) {
        // check min sites
        if (paramBool(request, "minsites_enable")) {
          data.minSites = paramInteger(feedback, "minimum sites",
              request, "minsites", 2l, 600l, 2l);
        }
        // check max sites
        if (paramBool(request, "maxsites_enable")) {
          data.maxSites = paramInteger(feedback, "maximum sites",
              request, "maxsites", 2l, 600l, 600l);
        }
        // check min sites is smaller than max sites
        if (data.minSites != null && data.maxSites != null && 
            data.minSites.longValue() > data.maxSites.longValue()) {
          feedback.whine("The minimum motif sites (" + data.minSites +
              ") must be less than or equal to the maximum motif sites (" +
              data.maxSites + ").");
        }
      }
      // get the background file
      data.bfile = paramFile(request, "bfile", bfileName);
      // get the flags
      data.shuffle = paramBool(request, "shuffle");
      data.palindrome = paramBool(request, "pal");
      data.norc = paramBool(request, "norc");
      error = false;
    } finally {
      if (error) deleteTempFiles(data);
    }
    return data;
  }

  private HTMLSub makeVerification(MemeJob data) {
    HTMLSub verify = this.tmplVerify.toSub();
    if (data.description != null) {
      verify.getSub("description").set("value", escapeHTML(data.description));
    } else {
      verify.empty("description");
    }
    verify.set("seqs_name", data.posSeq.getName());
    if (data.negSeq != null) {
      verify.getSub("negs_name").set("value", data.negSeq.getName());
    } else {
      verify.empty("negs_name");
    }
    verify.empty("zoops", "oops", "anr").reset(data.mode);
    verify.set("nmotifs", data.nMotifs);
    if (data.minSites != null) {
      verify.getSub("minsites").set("value", data.minSites.toString());
    } else {
      verify.empty("minsites");
    }
    if (data.maxSites != null) {
      verify.getSub("maxsites").set("value", data.maxSites.toString());
    } else {
      verify.empty("maxsites");
    }
    verify.set("minw", data.minWidth);
    verify.set("maxw", data.maxWidth);
    if (!data.norc) verify.empty("norc");
    if (!data.palindrome) verify.empty("pal");
    if (!data.shuffle) verify.empty("shuffle");
    if (data.bfile != null) {
      verify.getSub("bfile_name").set("value", data.bfile.getName());
    } else {
      verify.empty("bfile_name");
    }
    verify.set("alpha", data.posSeq.getAlphabet().toString());
    verify.set("seqs_count", data.posSeq.getCount());
    verify.set("seqs_min", data.posSeq.getMin());
    verify.set("seqs_max", data.posSeq.getMax());
    verify.set("seqs_avg", data.posSeq.getAverage());
    verify.set("seqs_total", data.posSeq.getTotal());
    if (data.negSeq != null) {
      HTMLSub negs_sect = verify.getSub("negs_section");
      negs_sect.set("count", data.negSeq.getCount());
      negs_sect.set("min", data.negSeq.getMin());
      negs_sect.set("max", data.negSeq.getMax());
      negs_sect.set("avg", data.negSeq.getAverage());
      negs_sect.set("total", data.negSeq.getTotal());
    } else {
      verify.empty("negs_section");
    }
    return verify;
  }

  private void submitToOpal(MemeJob data, HttpServletResponse response) throws IOException, ServletException {
    response.setContentType("text/html");
    this.tmplVerify2.toSub().set("job_details", this.makeVerification(data)).output(response.getWriter());
  }

  private static void deleteTempFiles(MemeJob data) {
    if (data.posSeq != null) data.posSeq.getFile().delete();
    if (data.negSeq != null) data.negSeq.getFile().delete();
    if (data.bfile != null) data.bfile.getFile().delete();
  }

  @Override
  public void doGet(HttpServletRequest request, HttpServletResponse response)
      throws IOException, ServletException {
    this.displayForm(response);
  }

  @Override
  public void doPost(HttpServletRequest request, HttpServletResponse response) 
      throws IOException, ServletException {
    if (request.getParameter("search") != null) {
      SubmitJobServlet.JobFeedback feedback = this.new JobFeedback(); 
      MemeJob data = checkParameters(feedback, request);
      if (!feedback.hasErrors()) {
        this.submitToOpal(data, response);
      } else {
        feedback.displayErrors(response);
      }
      deleteTempFiles(data);
    } else {
      this.displayForm(response);
    }
  }

  private static class MemeJob {
    public SequenceDataSource posSeq;
    public SequenceDataSource negSeq;
    public NamedFileDataSource bfile;
    public String mode;
    public String description;
    public long nMotifs;
    public long minWidth;
    public long maxWidth;
    public Long minSites;
    public Long maxSites;
    public boolean shuffle;
    public boolean palindrome;
    public boolean norc;
  }

}
