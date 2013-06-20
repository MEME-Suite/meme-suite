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


public class SubmitGlam2JobServlet extends SubmitJobServlet<SubmitGlam2JobServlet.Data> {
  private HTMLTemplate tmplMain;
  private HTMLTemplate tmplFoot;
  private HTMLTemplate tmplVerify;
  
  protected static class Data {
    public String email;
    public String description;
    public SequenceDataSource seq;
    public int minAlignedSeqs;
    public int initialAlignedCols;
    public int minAlignedCols;
    public int maxAlignedCols;
    public double deletePseudo;
    public double noDeletePseudo;
    public double insertPseudo;
    public double noInsertPseudo;
    public int replicates;
    public int iterations;
    public boolean norc;
    public boolean shuffle;
    public boolean embed;
  }

  public SubmitGlam2JobServlet() {
    super("GLAM2");
  }

  @Override
  public void init() throws ServletException {
    super.init();
    // load the template
    HTMLTemplateCache cache = (HTMLTemplateCache)this.getServletContext().getAttribute("au.edu.uq.imb.memesuite.cache");
    this.tmplMain = cache.loadAndCache("/WEB-INF/templates/glam2.tmpl");
    this.tmplFoot = cache.loadAndCache("/WEB-INF/templates/footer.tmpl");
    this.tmplVerify = cache.loadAndCache("/WEB-INF/templates/glam2_verify.tmpl");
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
    FileCoord.Name descriptionName = namer.createName("description.txt");
    // require sequences but don't allow weighted sequences.
    // require at least 2 sequences
    // require the sequence to be at least 8 characters long
    // limit to 60k
    // allow any alphabet
    SequenceSpec spec = new SequenceSpec(true, false, 2, null, 8, null, 60000l,
        EnumSet.allOf(Alphabet.class));
    // create the job data
    Data data =  new Data();
    boolean error = true;
    try {
      // get the email
      data.email = paramEmail(feedback, request, "email", "email_confirm");
      // get the description
      data.description = paramDescription(request, "description");
      // get the positive sequences
      data.seq = paramSequences(feedback, "sequences", request,
          "use_pasted", "pasted_sequences", "sequences", posSeqName, spec);
      // get the minimum aligned sequences
      data.minAlignedSeqs = paramInteger(feedback, "minimum aligned sequences",
          request, "min_seqs", 2, null, 2);
      // get the initial number of aligned columns
      data.initialAlignedCols = paramInteger(feedback, "initial aligned columns",
          request, "initial_cols", 2, 300, 0);
      // get the minimum number of aligned columns
      data.minAlignedCols = paramInteger(feedback, "minimum aligned columns",
          request, "min_cols", 2, 300, 0);
      // get the maximum number of aligned columns
      data.maxAlignedCols = paramInteger(feedback, "maximum aligned columns",
          request, "max_cols", 2, 300, 0);
      // check min is smaller than max
      if (data.minAlignedCols != 0 && data.maxAlignedCols != 0 && data.minAlignedCols > data.maxAlignedCols) {
        feedback.whine("The minimum number of aligned columns must be &le; " + 
            "the maximum number of aligned columns.");
      }
      // check initial is in range
      if (data.initialAlignedCols != 0) {
        if (data.minAlignedCols != 0 && data.minAlignedCols > data.initialAlignedCols) {
          feedback.whine("The initial number of aligned columns must be &ge; " +
              "the minimum number of aligned columns.");
        }
        if (data.maxAlignedCols != 0 && data.maxAlignedCols < data.initialAlignedCols) {
          feedback.whine("The initial number of aligned columns must be &le; " +
              "the maximum number of aligned columns.");
        }
      }
      // get the delete pseudocount
      data.deletePseudo = paramNumber(feedback, "pseudocount for delete",
          request, "pseudo_del", 0.0, null, 0.1);
      // get the no-delete pseudocount
      data.noDeletePseudo = paramNumber(feedback, "pseudocount for no-delete",
          request, "pseudo_nodel", 0.0, null, 2.0);
      // get the insert pseudocount
      data.insertPseudo = paramNumber(feedback, "pseudocount for insert",
          request, "pseudo_ins", 0.0, null, 0.02);
      // get the no-insert pseudocount
      data.noInsertPseudo = paramNumber(feedback, "pseudocount for no-insert",
          request, "pseudo_noins", 0.0, null, 1.0);
      // get the number of replicates
      data.replicates = paramInteger(feedback, "number of alignment replicates",
          request, "replicates", 1, 100, 10);
      // get the number of iterations without improvement
      data.iterations = paramInteger(feedback, "number of iterations without improvement",
          request, "max_iter", 1, 1000000, 2000);
      // get the flags
      data.norc = paramBool(request, "norc");
      data.shuffle = paramBool(request, "shuffle");
      data.embed = paramBool(request, "embed");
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
    verify.set("seqs_orig_name", escapeHTML(data.seq.getOriginalName()));
    verify.set("min_seqs", data.minAlignedSeqs);
    verify.set("min_cols", data.minAlignedCols);
    verify.set("max_cols", data.maxAlignedCols);
    verify.set("initial_cols", data.initialAlignedCols);
    verify.set("runs", data.replicates);
    verify.set("iter_no_impr", data.iterations);
    verify.set("del_pseudo", data.deletePseudo);
    verify.set("no_del_pseudo", data.noDeletePseudo);
    verify.set("ins_pseudo", data.insertPseudo);
    verify.set("no_ins_pseudo", data.noInsertPseudo);
    if (!data.norc) verify.empty("norc");
    if (!data.shuffle) verify.empty("shuffle");
    if (!data.embed) verify.empty("embed");
    setSequenceInfo(verify, "seqs_section", data.seq);
    return verify;
  }

  @Override
  protected String generateCommand(Data data) {
    StringBuilder args = new StringBuilder();
    addArgs(args, "-alpha", argAlpha(data.seq.getAlphabet()),
        "-min_seqs", data.minAlignedSeqs,
        "-min_cols", data.minAlignedCols,
        "-max_cols", data.maxAlignedCols,
        "-initial_cols", data.initialAlignedCols,
        "-runs", data.replicates,
        "-run_no_impr", data.iterations,
        "-del_pseudo", data.deletePseudo,
        "-no_del_pseudo", data.noDeletePseudo,
        "-ins_pseudo", data.insertPseudo,
        "-no_ins_pseudo", data.noInsertPseudo);
    if (!data.norc && data.seq.getAlphabet() != Alphabet.PROTEIN) {
      addArgs(args, "-rev_comp");
    }
    if (data.embed) addArgs(args, "-embed");
    addArgs(args, data.seq.getName());
    return args.toString();
  }

  @Override
  protected List<DataSource> getFileSources(Data data) {
    List<DataSource> sources = new ArrayList<DataSource>();
    if (data.seq != null) sources.add(data.seq);
    return sources;
  }

  @Override
  protected void cleanUp(Data data) {
    if (data.seq != null) data.seq.getFile().delete();
  }

  private static String argAlpha(Alphabet alph) {
    if (alph == null) throw new IllegalArgumentException("Alphabet should not be null");
    switch (alph) {
      case DNA:
      case RNA:
        return "DNA";
      case PROTEIN:
        return "PROTEIN";
      default:
        throw new Error("Unknown alphabet");
    }
  }
}

