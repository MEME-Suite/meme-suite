package au.edu.uq.imb.memesuite.servlet;

import au.edu.uq.imb.memesuite.data.Alphabet;
import au.edu.uq.imb.memesuite.data.NamedFileDataSource;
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

  protected class Data extends SubmitJob.JobData {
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

    public String getUserEmail() {
      return email;
    }
  
    public String getUserDescription() {
      return description;
    }
  
    public HTMLSub generateMessage() {
      HTMLSub verify = tmplVerify.toSub();
      setOptionalValue(verify, "description", description);
        verify.set("seqs_orig_name", posSeq.getOriginalName());
      if (negSeq != null) {
        setOptionalValue(verify, "negs_orig_name", negSeq.getOriginalName());
      }
      verify.empty("zoops", "oops", "anr").reset(mode);
      verify.set("nmotifs", nMotifs);
      setOptionalValue(verify, "minsites", minSites);
      setOptionalValue(verify, "maxsites", maxSites);
      verify.set("minw", minWidth);
      verify.set("maxw", maxWidth);
      if (!norc) verify.empty("norc");
      if (!palindrome) verify.empty("pal");
      if (!shuffle) verify.empty("shuffle");
      setOptionalValue(verify, "bfile_orig_name", (bfile != null ? bfile.getOriginalName() : null));
      setSequenceInfo(verify, "seqs_section", posSeq);
      setSequenceInfo(verify, "negs_section", negSeq);
      return verify;
    }
  
    public String generateCommand() {
      StringBuilder args = new StringBuilder();
      addArgs(args, "-alpha", argAlpha(posSeq.guessAlphabet()),
          "-mod", mode, "-nmotifs", nMotifs, "-minw", minWidth,
          "-maxw", maxWidth);
      if (minSites != null) addArgs(args, "-minsites", minSites);
      if (maxSites != null) addArgs(args, "-maxsites", maxSites);
      if (bfile != null) addArgs(args, "-bfile", bfile.getName());
      if (negSeq != null) addArgs(args, "-neg", negSeq.getName());
      if (norc) addArgs(args, "-norevcomp");
      if (palindrome) addArgs(args, "-pal");
      addArgs(args, posSeq.getName());
      return args.toString();
    }
  
    public List<DataSource> getFileSources() {
      List<DataSource> sources = new ArrayList<DataSource>();
      if (posSeq != null) sources.add(posSeq);
      if (negSeq != null) sources.add(negSeq);
      if (bfile != null) sources.add(bfile);
      return sources;
    }
  
    public void cleanUp() {
      if (posSeq != null) posSeq.getFile().delete();
      if (negSeq != null) negSeq.getFile().delete();
      if (bfile != null) bfile.getFile().delete();
    }

    @Override
    public void outputJson(JsonWr out) throws IOException {
      out.startArray();
      out.value(posSeq);
      if (negSeq != null) out.value(negSeq);
      if (bfile != null) out.value(bfile);
      out.endArray();
    }
  }

  public Meme() {
    super("MEME");
  }

  @Override
  public void init() throws ServletException {
    super.init();
    // load the template
    this.tmplMain = cache.loadAndCache("/WEB-INF/templates/meme.tmpl");
    this.tmplVerify = cache.loadAndCache("/WEB-INF/templates/meme_verify.tmpl");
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
    FileCoord.Name bfileName = namer.createName("background.bkg");
    namer.createName("description");
    namer.createName("address_file");
    SequenceSpec spec = new SequenceSpec(true, true, 1, null, 8, null, 60000l,
        EnumSet.allOf(Alphabet.class));
    // create the job data
    Data data = new Data();
    boolean error = true;
    try {
      // get the email
      data.email = jobDetails.getEmail(request, feedback);
      // get the description
      data.description = jobDetails.getDescription(request);
      // get the input sequences
      data.posSeq = (SequenceDataSource)sequences.getSequences(spec, posSeqName, request, feedback);
      // get the discriminative sequences
      if (paramBool(request, "discr")) {
        if (data.posSeq != null) {
          if (data.posSeq.guessAlphabet() == Alphabet.PROTEIN) {
            spec.setAllowedAlphabets(EnumSet.of(Alphabet.PROTEIN));
          } else {
            spec.setAllowedAlphabets(EnumSet.of(Alphabet.DNA, Alphabet.RNA));
          }
        }
        data.negSeq = (SequenceDataSource)control.getSequences(spec, negSeqName, request, feedback);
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
            data.minSites > data.maxSites) {
          feedback.whine("The minimum motif sites (" + data.minSites +
              ") must be less than or equal to the maximum motif sites (" +
              data.maxSites + ").");
        }
      }
      // get the background file
      data.bfile = paramBg(request, "bfile", bfileName);
      // get the flags
      data.shuffle = paramBool(request, "shuffle");
      data.palindrome = paramBool(request, "pal");
      data.norc = paramBool(request, "norc");
      error = false;
    } finally {
      if (error) data.cleanUp();
    }
    return data;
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
