package au.edu.uq.imb.memesuite.servlet;

import au.edu.uq.imb.memesuite.data.Alphabet;
import au.edu.uq.imb.memesuite.data.NamedFileDataSource;
import au.edu.uq.imb.memesuite.data.SequenceDataSource;
import au.edu.uq.imb.memesuite.servlet.util.*;
import au.edu.uq.imb.memesuite.template.HTMLSub;
import au.edu.uq.imb.memesuite.template.HTMLTemplate;
import au.edu.uq.imb.memesuite.template.HTMLTemplateCache;
import au.edu.uq.imb.memesuite.util.FileCoord;

import java.io.*;
import java.util.*;

import javax.activation.DataSource;
import javax.servlet.*;
import javax.servlet.http.*;

import static au.edu.uq.imb.memesuite.servlet.util.WebUtils.*;

public class Meme extends SubmitJob<Meme.Data> {
  private HTMLTemplate tmplMain;
  private HTMLTemplate tmplVerify;
  private ComponentHeader header;
  private ComponentSequences sequences;
  private ComponentSequences control;
  private ComponentJobDetails jobDetails;
  private ComponentAdvancedOptions advancedOptions;
  private ComponentSubmitReset submitReset;
  private ComponentFooter footer;

  protected static class Data {
    public String email;
    public String description;
    public SequenceDataSource posSeq;
    public SequenceDataSource negSeq;
    public NamedFileDataSource bfile;
    public String mode;
    public int nMotifs;
    public int minWidth;
    public int maxWidth;
    public Integer minSites;
    public Integer maxSites;
    public boolean shuffle;
    public boolean palindrome;
    public boolean norc;
  }

  public Meme() {
    super("MEME");
  }

  @Override
  public void init() throws ServletException {
    super.init();
    // load the template
    HTMLTemplateCache cache = (HTMLTemplateCache)this.getServletContext().getAttribute("au.edu.uq.imb.memesuite.cache");
    this.tmplMain = cache.loadAndCache("/WEB-INF/templates/meme.tmpl");
    this.tmplVerify = cache.loadAndCache("/WEB-INF/templates/meme_verify.tmpl");
    header = new ComponentHeader(cache, version, tmplMain.getSubtemplate("header"));
    sequences = new ComponentSequences(cache, tmplMain.getSubtemplate("sequences"), null);
    control = new ComponentSequences(cache, tmplMain.getSubtemplate("control"), null);
    jobDetails = new ComponentJobDetails(cache);
    advancedOptions = new ComponentAdvancedOptions(cache);
    submitReset = new ComponentSubmitReset(cache);
    footer = new ComponentFooter(cache, version, contact, devContact);
  }

  @Override
  protected void displayForm(HttpServletRequest request, HttpServletResponse response) throws IOException {
    HTMLSub main = this.tmplMain.toSub();
    main.set("help", new HTMLSub[]{header.getHelp(), sequences.getHelp(),
        jobDetails.getHelp(), advancedOptions.getHelp(), submitReset.getHelp(),
        footer.getHelp()});
    main.set("header", header.getComponent());
    main.set("sequences", sequences.getComponent("sequences"));
    main.set("control", control.getComponent("control_sequences"));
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
    FileCoord.Name bfileName = namer.createName("background.bkg");
    FileCoord.Name descriptionName = namer.createName("description.txt");
    SequenceSpec spec = new SequenceSpec(true, true, 1, null, 8, null, 60000l,
        EnumSet.allOf(Alphabet.class));
    // create the job data
    Data data = new Data();
    boolean error = true;
    try {
      // get the email
      data.email = paramEmail(feedback, request, "email", "email_confirm");
      // get the input sequences
      data.posSeq = paramSequences(feedback, "sequences", request,
          "use_pasted", "pasted_sequences", "sequences", posSeqName, spec);
      // get the discriminative sequences
      if (paramBool(request, "discr")) {
        if (data.posSeq != null) {
          if (data.posSeq.getAlphabet() == Alphabet.PROTEIN) {
            spec.setAllowedAlphabets(EnumSet.of(Alphabet.PROTEIN));
          } else {
            spec.setAllowedAlphabets(EnumSet.of(Alphabet.DNA, Alphabet.RNA));
          }
        }
        data.negSeq = paramSequences(feedback, "control sequences",
            request, "use_discr_pasted", "discr_pasted_sequences",
            "discr_sequences", negSeqName, spec);
      }
      // get the site distribution mode
      data.mode = paramChoice(request, "dist", "zoops", "oops", "anr");
      // get the number of motifs
      data.nMotifs = paramInteger(feedback, "maximum motifs",
          request, "nmotifs", 1, null, 3);
      // get the minimum motif width
      data.minWidth = paramInteger(feedback, "minimum width",
          request, "minw", 2, 300, 6);
      // get the maximum motif width
      data.maxWidth = paramInteger(feedback, "maximum width",
          request, "maxw", 2, 300, 50);
      // check min width is smaller than max width
      if (data.minWidth > data.maxWidth) {
        feedback.whine("The minimum width (" + data.minWidth + ") must be " +
            "less than or equal to the maximum motif width (" + data.maxWidth +
            ").");
      }
      // get the description
      data.description = paramDescription(request, "description");
      // check for optional site bounds
      if (!data.mode.equals("oops")) {
        // check min sites
        if (paramBool(request, "minsites_enable")) {
          data.minSites = paramInteger(feedback, "minimum sites",
              request, "minsites", 2, 600, 2);
        }
        // check max sites
        if (paramBool(request, "maxsites_enable")) {
          data.maxSites = paramInteger(feedback, "maximum sites",
              request, "maxsites", 2, 600, 600);
        }
        // check min sites is smaller than max sites
        if (data.minSites != null && data.maxSites != null && 
            data.minSites.intValue() > data.maxSites.intValue()) {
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
    verify.set("seqs_orig_name", data.posSeq.getOriginalName());
    setOptionalValue(verify, "negs_orig_name", (data.negSeq != null ? data.negSeq.getOriginalName() : null));
    verify.empty("zoops", "oops", "anr").reset(data.mode);
    verify.set("nmotifs", data.nMotifs);
    setOptionalValue(verify, "minsites", data.minSites);
    setOptionalValue(verify, "maxsites", data.maxSites);
    verify.set("minw", data.minWidth);
    verify.set("maxw", data.maxWidth);
    if (!data.norc) verify.empty("norc");
    if (!data.palindrome) verify.empty("pal");
    if (!data.shuffle) verify.empty("shuffle");
    setOptionalValue(verify, "bfile_orig_name", (data.bfile != null ? data.bfile.getOriginalName() : null));
    setSequenceInfo(verify, "seqs_section", data.posSeq);
    setSequenceInfo(verify, "negs_section", data.negSeq);
    return verify;
  }

  @Override
  protected String generateCommand(Data data) {
    StringBuilder args = new StringBuilder();
    addArgs(args, "-alpha", argAlpha(data.posSeq.getAlphabet()),
        "-mod", data.mode, "-nmotifs", data.nMotifs, "-minw", data.minWidth,
        "-maxw", data.maxWidth);
    if (data.minSites != null) addArgs(args, "-minsites", data.minSites);
    if (data.maxSites != null) addArgs(args, "-maxsites", data.maxSites);
    if (data.bfile != null) addArgs(args, "-bfile", data.bfile.getName());
    if (data.negSeq != null) addArgs(args, "-neg", data.negSeq.getName());
    if (data.norc) addArgs(args, "-norevcomp");
    if (data.palindrome) addArgs(args, "-pal");
    addArgs(args, data.posSeq.getName());
    return args.toString();
  }

  @Override
  protected List<DataSource> getFileSources(Data data) {
    List<DataSource> sources = new ArrayList<DataSource>();
    if (data.posSeq != null) sources.add(data.posSeq);
    if (data.negSeq != null) sources.add(data.negSeq);
    if (data.bfile != null) sources.add(data.bfile);
    return sources;
  }

  @Override
  protected void cleanUp(Data data) {
    if (data.posSeq != null) data.posSeq.getFile().delete();
    if (data.negSeq != null) data.negSeq.getFile().delete();
    if (data.bfile != null) data.bfile.getFile().delete();
  }

  private static String argAlpha(Alphabet alph) {
    if (alph == null) throw new IllegalArgumentException("Alphabet should not be null");
    switch (alph) {
      case DNA:
      case RNA:
        return "dna";
      case PROTEIN:
        return "protein";
      default:
        throw new Error("Unknown alphabet");
    }
  }
}
