package au.edu.uq.imb.memesuite;

import java.io.*;
import java.text.ParseException;
import java.util.*;

import javax.activation.DataSource;
import javax.servlet.*;
import javax.servlet.http.*;

import static au.edu.uq.imb.memesuite.WebUtils.*;


public class SubmitDremeJobServlet extends SubmitJobServlet<SubmitDremeJobServlet.Data> {
  private HTMLTemplate tmplMain;
  private HTMLTemplate tmplFoot;
  private HTMLTemplate tmplVerify;
  
  protected static class Data {
    public String email;
    public SequenceDataSource posSeq;
    public SequenceDataSource negSeq;

  }

  public SubmitDremeJobServlet() {
    super("DREME");
  }

  @Override
  public void init() throws ServletException {
    super.init();
    // load the template
    try {
      this.tmplMain = HTMLTemplate.load(this.getServletContext().getResourceAsStream(
            "/WEB-INF/templates/dreme.tmpl"));
      this.tmplFoot = HTMLTemplate.load(this.getServletContext().getResourceAsStream(
            "/WEB-INF/templates/footer.tmpl"));
      this.tmplVerify = HTMLTemplate.load(this.getServletContext().getResourceAsStream(
            "/WEB-INF/templates/dreme_verify.tmpl"));
    } catch (IOException e) {
      throw new ServletException("Unable to read template file", e);
    } catch (ParseException e) {
      throw new ServletException("Template file contains errors.", e);
    }
  }

  @Override
  protected void displayForm(HttpServletRequest request, HttpServletResponse response) throws IOException {
    HTMLSub foot = this.tmplFoot.toSub();
    foot.set("version", this.version);
    foot.set("help_email", this.devContact);
    foot.set("help_email_enc", escapeHTML(this.devContact));
    HTMLSub main = this.tmplMain.toSub();
    main.set("version", this.version);
    main.set("footer", foot);
    response.setContentType("text/html");
    main.output(response.getWriter());
  }

  @Override
  protected Data checkParameters(FeedbackHandler feedback,
      HttpServletRequest request) throws IOException, ServletException {
    // setup default file names
    FileCoord namer = new FileCoord();
    FileCoord.Name posSeqName = namer.createName("sequences.fa");
    FileCoord.Name negSeqName = namer.createName("control_sequences.fa");
    FileCoord.Name descriptionName = namer.createName("description.txt");
    SequenceSpec spec = new SequenceSpec();
    spec.setAllowedAlphabets(EnumSet.of(Alphabet.DNA, Alphabet.RNA));
    // create the job data
    Data data =  new Data();
    boolean error = true;
    try {
      data.posSeq = paramSequences(feedback, "sequences", request,
          "use_pasted", "pasted_sequences", "sequences", posSeqName, spec);
      // TODO check count and alphabet
      // get the discriminative sequences
      if (paramBool(request, "discr")) {
        data.negSeq = paramSequences(feedback, "control sequences",
            request, "use_discr_pasted", "discr_pasted_sequences",
            "discr_sequences", negSeqName, spec);
        // TODO check count and alphabet
      }

      error = false;
    } finally {
      if (error) this.cleanUp(data);
    }
    return data;
  }

  @Override
  protected String getUserEmail(Data data) {
    return data.email;
  }

  @Override
  protected HTMLSub generateMessage(Data data) {
    return this.tmplVerify.toSub(); //TODO stub
  }

  @Override
  protected String generateCommand(Data data) {
    return null; //TODO stub
  }

  @Override
  protected List<DataSource> getFileSources(Data data) {
    return new ArrayList<DataSource>(); //TODO stub
  }

  @Override
  protected void cleanUp(Data data) {

  }
}

