package au.edu.uq.imb.memesuite.servlet;

import au.edu.uq.imb.memesuite.data.Alphabet;
import au.edu.uq.imb.memesuite.data.SequenceDataSource;
import au.edu.uq.imb.memesuite.template.HTMLSub;
import au.edu.uq.imb.memesuite.template.HTMLTemplate;
import au.edu.uq.imb.memesuite.template.HTMLTemplateCache;
import au.edu.uq.imb.memesuite.util.FileCoord;
import au.edu.uq.imb.memesuite.servlet.util.FeedbackHandler;
import au.edu.uq.imb.memesuite.servlet.util.SequenceSpec;

import java.io.*;
import java.util.*;

import javax.activation.DataSource;
import javax.servlet.*;
import javax.servlet.http.*;

import static au.edu.uq.imb.memesuite.servlet.util.WebUtils.*;


public class SubmitDremeJobServlet extends SubmitJobServlet<SubmitDremeJobServlet.Data> {
  private HTMLTemplate tmplMain;
  private HTMLTemplate tmplFoot;
  private HTMLTemplate tmplVerify;
  
  protected static class Data {
    public String email;
    public String description;
    public SequenceDataSource posSeq;
    public SequenceDataSource negSeq;
    public double ethresh;
    public Integer nMotifs;
    public boolean norc;
  }

  public SubmitDremeJobServlet() {
    super("DREME");
  }

  @Override
  public void init() throws ServletException {
    super.init();
    // load the template
    HTMLTemplateCache cache = (HTMLTemplateCache)this.getServletContext().getAttribute("au.edu.uq.imb.memesuite.cache");
    this.tmplMain = cache.loadAndCache("/WEB-INF/templates/dreme.tmpl");
    this.tmplFoot = cache.loadAndCache("/WEB-INF/templates/footer.tmpl");
    this.tmplVerify = cache.loadAndCache("/WEB-INF/templates/dreme_verify.tmpl");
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
    // require sequences but don't allow weighted sequences.
    // require at least 2 sequences (not enough, but we have to start somewhere)
    // require DNA or RNA
    SequenceSpec spec = new SequenceSpec(true, false, 2, null, 8, null, null,
        EnumSet.of(Alphabet.DNA, Alphabet.RNA));
    // create the job data
    Data data =  new Data();
    boolean error = true;
    try {
      // get the email
      data.email = paramEmail(feedback, request, "email", "email_confirm");
      // get the description
      data.description = paramDescription(request, "description");
      // get the positive sequences
      data.posSeq = paramSequences(feedback, "sequences", request,
          "use_pasted", "pasted_sequences", "sequences", posSeqName, spec);
      // get the discriminative sequences
      if (paramBool(request, "discr")) {
        data.negSeq = paramSequences(feedback, "control sequences",
            request, "use_discr_pasted", "discr_pasted_sequences",
            "discr_sequences", negSeqName, spec);
      }
      // E-value threshold
      data.ethresh = paramNumber(feedback, "<i>E</i>-value threshold", request,
          "ethresh", 0.0, null, 0.05);
      // motif count
      if (paramBool(request, "nmotifs_enable")) {
        data.nMotifs = paramInteger(feedback, "Motif count", request, "nmotifs", 1, null, 10);
      }
      // no reverse complement
      data.norc = paramBool(request, "norc");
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
    HTMLSub verify = this.tmplVerify.toSub();
    setOptionalValue(verify, "description", data.description);
    verify.set("seqs_orig_name", escapeHTML(data.posSeq.getOriginalName()));
    setOptionalValue(verify, "negs_orig_name", (data.negSeq != null ? escapeHTML(data.negSeq.getOriginalName()) : null));
    verify.set("ethresh", data.ethresh);
    setOptionalValue(verify, "nmotifs", data.nMotifs);
    if (!data.norc) verify.empty("norc");
    setSequenceInfo(verify, "seqs_section", data.posSeq);
    setSequenceInfo(verify, "negs_section", data.negSeq);
    return verify;
  }

  @Override
  protected String generateCommand(Data data) {
    StringBuilder args = new StringBuilder();
    if (data.norc) addArgs(args, "-norc");
    addArgs(args, "-e", data.ethresh);
    if (data.nMotifs != null) addArgs(args, "-m", data.nMotifs);
    if (data.negSeq != null) addArgs(args, "-n", data.negSeq.getName());
    addArgs(args, data.posSeq.getName());
    return args.toString();
  }

  @Override
  protected List<DataSource> getFileSources(Data data) {
    List<DataSource> sources = new ArrayList<DataSource>();
    if (data.posSeq != null) sources.add(data.posSeq);
    if (data.negSeq != null) sources.add(data.negSeq);
    return sources;
  }

  @Override
  protected void cleanUp(Data data) {
    if (data.posSeq != null) data.posSeq.getFile().delete();
    if (data.negSeq != null) data.negSeq.getFile().delete();
  }
}

