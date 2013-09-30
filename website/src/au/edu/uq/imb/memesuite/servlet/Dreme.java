package au.edu.uq.imb.memesuite.servlet;

import au.edu.uq.imb.memesuite.data.Alphabet;
import au.edu.uq.imb.memesuite.data.SequenceDataSource;
import au.edu.uq.imb.memesuite.servlet.util.*;
import au.edu.uq.imb.memesuite.template.HTMLSub;
import au.edu.uq.imb.memesuite.template.HTMLTemplate;
import au.edu.uq.imb.memesuite.util.FileCoord;
import au.edu.uq.imb.memesuite.util.JsonWr;

import java.io.*;
import java.util.*;

import javax.activation.DataSource;
import javax.servlet.*;
import javax.servlet.http.*;

import static au.edu.uq.imb.memesuite.servlet.util.WebUtils.*;


public class Dreme extends SubmitJob<Dreme.Data> {
  private HTMLTemplate tmplMain;
  private HTMLTemplate tmplVerify;
  private ComponentHeader header;
  private ComponentSequences sequences;
  private ComponentSequences control;
  private ComponentJobDetails jobDetails;
  private ComponentAdvancedOptions advancedOptions;
  private ComponentSubmitReset submitReset;
  private ComponentFooter footer;
  
  protected class Data extends SubmitJob.JobData {
    public String email;
    public String description;
    public SequenceDataSource posSeq;
    public SequenceDataSource negSeq;
    public double ethresh;
    public Integer nMotifs;
    public boolean norc;

    @Override
    public String getUserEmail() {
      return email;
    }
  
    @Override
    public String getUserDescription() {
      return description;  // generated code
    }
  
    @Override
    public HTMLSub generateMessage() {
      HTMLSub verify = tmplVerify.toSub();
      setOptionalValue(verify, "description", description);
      verify.set("seqs_orig_name", escapeHTML(posSeq.getOriginalName()));
      setOptionalValue(verify, "negs_orig_name", (negSeq != null ? escapeHTML(negSeq.getOriginalName()) : null));
      verify.set("ethresh", ethresh);
      setOptionalValue(verify, "nmotifs", nMotifs);
      if (!norc) verify.empty("norc");
      setSequenceInfo(verify, "seqs_section", posSeq);
      setSequenceInfo(verify, "negs_section", negSeq);
      return verify;
    }
  
    @Override
    public String generateCommand() {
      StringBuilder args = new StringBuilder();
      if (norc) addArgs(args, "-norc");
      addArgs(args, "-e", ethresh);
      if (nMotifs != null) addArgs(args, "-m", nMotifs);
      if (negSeq != null) addArgs(args, "-n", negSeq.getName());
      addArgs(args, posSeq.getName());
      return args.toString();
    }
  
    @Override
    public List<DataSource> getFileSources() {
      List<DataSource> sources = new ArrayList<DataSource>();
      if (posSeq != null) sources.add(posSeq);
      if (negSeq != null) sources.add(negSeq);
      return sources;
    }
  
    @Override
    public void cleanUp() {
      if (posSeq != null) posSeq.getFile().delete();
      if (negSeq != null) negSeq.getFile().delete();
    }

    @Override
    public void outputJson(JsonWr out) throws IOException {
      out.startArray();
      out.value(posSeq);
      if (negSeq != null) out.value(negSeq);
      out.endArray();
    }
  }

  public Dreme() {
    super("DREME");
  }

  @Override
  public void init() throws ServletException {
    super.init();
    // load the template
    this.tmplMain = cache.loadAndCache("/WEB-INF/templates/dreme.tmpl");
    this.tmplVerify = cache.loadAndCache("/WEB-INF/templates/dreme_verify.tmpl");
    header = new ComponentHeader(cache, msp.getVersion(), tmplMain.getSubtemplate("header"));
    sequences = new ComponentSequences(cache, tmplMain.getSubtemplate("sequences"), null);
    control = new ComponentSequences(cache, tmplMain.getSubtemplate("control"), null);
    jobDetails = new ComponentJobDetails(cache);
    advancedOptions = new ComponentAdvancedOptions(cache);
    submitReset = new ComponentSubmitReset(cache);
    footer = new ComponentFooter(cache, msp);
  }

  @Override
  protected void displayForm(HttpServletRequest request, HttpServletResponse response) throws IOException {
    HTMLSub main = this.tmplMain.toSub();
    main.set("help", new HTMLSub[]{header.getHelp(), sequences.getHelp(),
        jobDetails.getHelp(), advancedOptions.getHelp(), submitReset.getHelp(),
        footer.getHelp()});
    main.set("header", header.getComponent());
    main.set("sequences", sequences.getComponent());
    main.set("control", control.getComponent());
    main.set("job_details", jobDetails.getComponent());
    main.set("advanced_options", advancedOptions.getComponent());
    main.set("submit_reset", submitReset.getComponent());
    main.set("footer", footer.getComponent());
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
    namer.createName("description");
    namer.createName("address_file");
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
      data.posSeq = (SequenceDataSource)sequences.getSequences(spec, posSeqName, request, feedback);
      // get the discriminative sequences
      if (paramBool(request, "discr")) {
        data.negSeq = (SequenceDataSource)control.getSequences(spec, negSeqName, request, feedback);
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
      if (error) data.cleanUp();
    }
    return data;
  }

}

