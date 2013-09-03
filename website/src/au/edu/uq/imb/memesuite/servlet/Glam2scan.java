package au.edu.uq.imb.memesuite.servlet;

import au.edu.uq.imb.memesuite.data.Alphabet;
import au.edu.uq.imb.memesuite.data.MotifDataSource;
import au.edu.uq.imb.memesuite.data.SequenceDataSource;
import au.edu.uq.imb.memesuite.data.SequenceInfo;
import au.edu.uq.imb.memesuite.db.SequenceDB;
import au.edu.uq.imb.memesuite.db.SequenceDBList;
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


public class Glam2scan extends SubmitJob<Glam2scan.Data> {
  private HTMLTemplate tmplMain;
  private HTMLTemplate tmplVerify;
  private ComponentHeader header;
  private ComponentGlam2Motifs glam2Motifs;
  private ComponentSequences sequences;
  private ComponentJobDetails jobDetails;
  private ComponentAdvancedOptions advBtn;
  private ComponentSubmitReset submitReset;
  private ComponentFooter footer;
  
  protected static class Data {
    public String email;
    public String description;
    public MotifDataSource motifs;
    public SequenceInfo sequences;
    public int alignments;
    public boolean scanBothStrands;
  }

  public Glam2scan() {
    super("GLAM2SCAN");
  }

  @Override
  public void init() throws ServletException {
    super.init();
    // load the template
    ServletContext context = this.getServletContext();
    HTMLTemplateCache cache = (HTMLTemplateCache)context.getAttribute("au.edu.uq.imb.memesuite.cache");
    SequenceDBList sequenceDB = (SequenceDBList)context.getAttribute("au.edu.uq.imb.memesuite.sequencedb");
    this.tmplMain = cache.loadAndCache("/WEB-INF/templates/glam2scan.tmpl");
    this.tmplVerify = cache.loadAndCache("/WEB-INF/templates/glam2scan_verify.tmpl");
    header = new ComponentHeader(cache, version, tmplMain.getSubtemplate("header"));
    glam2Motifs = new ComponentGlam2Motifs(cache, tmplMain.getSubtemplate("motifs"));
    sequences = new ComponentSequences(cache, tmplMain.getSubtemplate("sequences"), sequenceDB);
    jobDetails = new ComponentJobDetails(cache);
    advBtn = new ComponentAdvancedOptions(cache);
    submitReset = new ComponentSubmitReset(cache);
    footer = new ComponentFooter(cache, version, contact, devContact);
  }

  @Override
  protected void displayForm(HttpServletRequest request, HttpServletResponse response) throws IOException {
    HTMLSub main = tmplMain.toSub();
    main.set("help", new HTMLSub[]{header.getHelp(), sequences.getHelp(),
        jobDetails.getHelp(), advBtn.getHelp(), submitReset.getHelp(),
        footer.getHelp()});
    main.set("header", header.getComponent());
    main.set("motifs", glam2Motifs.getComponent());
    main.set("sequences", sequences.getComponent());
    main.set("job_details", jobDetails.getComponent());
    main.set("advanced_options", advBtn.getComponent());
    main.set("submit_reset", submitReset.getComponent());
    main.set("footer", footer.getComponent());
    response.setContentType("text/html");
    main.output(response.getWriter());
  }

  @Override
  protected Data checkParameters(FeedbackHandler feedback,
      HttpServletRequest request) throws IOException, ServletException {
    FileCoord namer = new FileCoord();
    FileCoord.Name glam2MotifsName = namer.createName("motifs.glam2");
    FileCoord.Name sequencesName = namer.createName("sequences.fa");
    SequenceSpec spec = new SequenceSpec(true, false, 1, null, 8, null, 60000l,
        EnumSet.allOf(Alphabet.class));
    namer.createName("description");
    Data data = new Data();
    data.email = jobDetails.getEmail(request, feedback);
    data.description = jobDetails.getDescription(request);
    data.motifs = glam2Motifs.getGlam2Motifs(glam2MotifsName, request, feedback);
    if (data.motifs != null) spec.setAllowedAlphabets(EnumSet.of(data.motifs.getAlphabet()));
    data.sequences = sequences.getSequences(spec, sequencesName, request, feedback);
    data.alignments = 25; //TODO
    data.scanBothStrands = (data.motifs == null || data.motifs.getAlphabet() == Alphabet.DNA); //TODO
    return data;
  }

  @Override
  protected String getUserEmail(Data data) {
    return data.email;
  }

  @Override
  protected String getUserDescription(Data data) {
    return data.description;  // generated code
  }

  @Override
  protected HTMLSub generateMessage(Data data) {
    return this.tmplVerify.toSub(); //TODO stub
  }

  @Override
  protected String generateCommand(Data data) {
//    glam2scan_webservice [options] <glam2 alignment> <db sequences>
//
//      Options:
//        -alpha [DNA|PROTEIN]  alphabet
//        -aligns <n>           number of alignments to report
//        -up_seqs <file>       uploaded sequences
//        -revcomp              examine both strands
//        -help                 brief help message
    StringBuilder args = new StringBuilder();
    addArgs(args, "-alpha", data.motifs.getAlphabet().name());
    addArgs(args, "-aligns", data.alignments);
    if (data.sequences instanceof SequenceDataSource) {
      addArgs(args, "-up_seqs", ((SequenceDataSource) data.sequences).getName());
    }
    if (data.scanBothStrands) addArgs(args, "-revcomp");
    addArgs(args, data.motifs.getName());
    if (data.sequences instanceof SequenceDB) {
      addArgs(args, ((SequenceDB) data.sequences).getSequenceName());
    }
    return args.toString();
  }

  @Override
  protected List<DataSource> getFileSources(Data data) {
    List<DataSource> sources = new ArrayList<DataSource>();
    if (data.motifs != null) sources.add(data.motifs);
    if (data.sequences != null && data.sequences instanceof SequenceDataSource) {
      sources.add((SequenceDataSource)data.sequences);
    }
    return sources;
  }

  @Override
  protected void cleanUp(Data data) {
    if (data.motifs != null) data.motifs.getFile().delete();
    if (data.sequences != null && data.sequences instanceof SequenceDataSource) {
      ((SequenceDataSource) data.sequences).getFile().delete();
    }
  }
}

