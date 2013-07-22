package au.edu.uq.imb.memesuite.db;

import au.edu.uq.imb.memesuite.data.Alphabet;
import au.edu.uq.imb.memesuite.util.MultiSourceStatus;
import au.edu.uq.imb.memesuite.util.Progress;
import org.sqlite.SQLiteDataSource;
import org.xeustechnologies.jtar.TarEntry;
import org.xeustechnologies.jtar.TarInputStream;

import java.io.*;
import java.sql.Connection;
import java.sql.PreparedStatement;
import java.sql.ResultSet;
import java.sql.SQLException;
import java.util.Enumeration;
import java.util.concurrent.Callable;
import java.util.concurrent.locks.ReadWriteLock;
import java.util.concurrent.locks.ReentrantReadWriteLock;
import java.util.logging.Level;
import java.util.logging.Logger;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;
import java.util.zip.ZipEntry;
import java.util.zip.ZipFile;
import java.util.zip.ZipInputStream;

import static au.edu.uq.imb.memesuite.db.SQL.*;
import static au.edu.uq.imb.memesuite.db.SQL.INSERT_SEQUENCE_FILE;

/**
 * TODO input description
 */
public abstract class SequenceProcessor implements Callable<Void> {
  private SQLiteDataSource dataSource;
  private ReadWriteLock dbLock;
  private File binDir;
  private File dbDir;
  private MultiSourceStatus multiStatus;
  private Progress progress;

  private static Pattern statsPattern = Pattern.compile("^(\\d+) (\\d+) (\\d+) (\\d+\\.\\d+) (\\d+)$");
  private static Logger logger = Logger.getLogger("au.edu.uq.imb.memesuite.updatedb.processor");

  public SequenceProcessor(SQLiteDataSource dataSource,
      ReentrantReadWriteLock dbLock, File binDir, File dbDir,
      MultiSourceStatus multiStatus) {
    this.dataSource = dataSource;
    this.dbLock = dbLock;
    this.binDir = binDir;
    this.dbDir = dbDir;
    this.multiStatus = multiStatus;
    progress = null; // created in call
  }

  public class FastaGetMarkovProgressMonitor extends Thread {
    private InputStream stderr;

    public FastaGetMarkovProgressMonitor(InputStream stderr) {
      this.stderr = stderr;
    }

    public void run() {
      BufferedReader in = null;
      try {
        in = new BufferedReader(new InputStreamReader(stderr));
        String line;
        while ((line = in.readLine()) != null) {
          try {
            progress.setTaskPartDone(Long.parseLong(line));
          } catch (NumberFormatException e) {
            // ignore
          }
        }
        in.close();
      } catch (IOException e) {
        // ignore
      } finally {
        if (in != null) {
          try {
            in.close();
          } catch (IOException e) {
            //ignore
          }
        }
      }
    }

  }

  public class FastaGetMarkovSummaryMonitor extends Thread {
    private InputStream stdout;

    private long seqCount = 0l;
    private long seqMinLen = 0l;
    private long seqMaxLen = 0l;
    private long seqTotalLen = 0l;
    private double seqAvgLen = 0.0;
    private double seqStdDLen = 0.0;
    private volatile boolean foundSummary;

    public FastaGetMarkovSummaryMonitor(InputStream stdout) {
      this.stdout = stdout;
      seqCount = 0l; seqMinLen = 0l; seqMaxLen = 0l; seqTotalLen = 0l;
      seqAvgLen = 0.0; seqStdDLen = 0.0;
      foundSummary = false;
    }

    public void run() {
      BufferedReader in = null;
      try {
        in = new BufferedReader(new InputStreamReader(stdout));
        String line;
        while ((line = in.readLine()) != null) {
          Matcher m = statsPattern.matcher(line);
          if (m.matches()) {
            try {
              seqCount = Long.parseLong(m.group(1), 10);
              seqMinLen = Long.parseLong(m.group(2), 10);
              seqMaxLen = Long.parseLong(m.group(3), 10);
              seqAvgLen = Double.parseDouble(m.group(4));
              seqStdDLen = 0.0;//TODO need to modifiy fasta-get-markov to calculate standard deviation
              seqTotalLen = Long.parseLong(m.group(5), 10);
              foundSummary = true;
            } catch (NumberFormatException e) {
              // ignore
            }
          }
        }
        in.close();
        in = null;
      } catch (IOException e) {
        // ignore
      } finally {
        if (in != null) {
          try {
            in.close();
          } catch (IOException e) {
            //ignore
          }
        }
      }
    }

    public boolean summaryFound() {
      return foundSummary;
    }

    public void storeSummary(Source genome) {
      genome.setStats(seqCount, seqMinLen, seqMaxLen, seqAvgLen, seqStdDLen, seqTotalLen);
    }

  }

  private boolean isZip(File file) {
    return file.getName().endsWith(".zip");
  }

  private boolean isGzipTar(File file) {
    return file.getName().endsWith(".tar.gz");
  }

  private String ext(Alphabet alphabet) {
    switch (alphabet) {
      case RNA:
        return ".fra";
      case DNA:
        return ".fna";
      case PROTEIN:
        return ".faa";
    }
    return ".fa";
  }

  private void unpackZip(Source genome, OutputStream sequenceOut) throws IOException, InterruptedException {
    logger.log(Level.INFO, "Treating \"" + genome.getPackedFile() + "\" as ZIP.");
    ZipInputStream zis = null;
    ZipEntry entry;
    int read;
    byte[] buffer = new byte[2048];
    try {
      // calculate the total output size
      long totalSize = 0;
      ZipFile zipFile = new ZipFile(genome.getPackedFile());
      Enumeration<? extends ZipEntry> zipEntries = zipFile.entries();
      while (zipEntries.hasMoreElements()) {
        entry = zipEntries.nextElement();
        if (!entry.isDirectory() && entry.getName().endsWith(".fa")) {
          totalSize += entry.getSize();
        }
      }
      // unzip the files
      progress.setTaskProgress(0, totalSize);
      zis = new ZipInputStream(new FileInputStream(genome.getPackedFile()));
      while ((entry = zis.getNextEntry()) != null) {
        if (Thread.interrupted()) throw new InterruptedException();
        if (!entry.isDirectory() && entry.getName().endsWith(".fa")) {
          while ((read = zis.read(buffer)) != -1) {
            if (Thread.interrupted()) throw new InterruptedException();
            sequenceOut.write(buffer, 0, read);
            progress.addTaskPartDone(read);
          }
          sequenceOut.write('\n'); // just in case the sequence doesn't end with a newline
        }
      }
      zis.closeEntry();
      zis.close();
      zis = null;
    } finally {
      if (zis != null) {
        try {
          zis.close();
        } catch (IOException e) {
          //ignore
        }
      }
    }
  }

  private void unpackTarGzip(Source genome, OutputStream sequenceOut) throws IOException, InterruptedException {
    logger.log(Level.INFO, "Treating \"" + genome.getPackedFile() + "\" as GZIPed TAR.");
    TarInputStream tis = null;
    TarEntry entry;
    int read;
    byte[] buffer = new byte[2048];
    try {
      // untar the files
      tis = new TarInputStream(new BufferedInputStream(new GZIPInputStream(new FileInputStream(genome.getPackedFile()))));
      while ((entry = tis.getNextEntry()) != null) {
        if (Thread.interrupted()) throw new InterruptedException();
        if (!entry.isDirectory() && entry.getName().endsWith(".fa")) {
          while ((read = tis.read(buffer)) != -1) {
            if (Thread.interrupted()) throw new InterruptedException();
            sequenceOut.write(buffer, 0, read);
            progress.addTaskPartDone(read);
          }
          sequenceOut.write('\n');
        }
      }
      sequenceOut.flush();
      tis.close();
      tis = null;
    } finally {
      if (tis != null) {
        try {
          tis.close();
        } catch (IOException e) {
          // ignore
        }
      }
    }
  }

  private void unpackGzip(Source genome, OutputStream sequenceOut) throws IOException, InterruptedException {
    logger.log(Level.INFO, "Treating \"" + genome.getPackedFile() + "\" as GZIPed FASTA.");
    GZIPInputStream gis = null;
    int read;
    byte[] buffer = new byte[2048];
    try {
      gis = new GZIPInputStream(new FileInputStream(genome.getPackedFile()));
      while ((read = gis.read(buffer)) != -1) {
        if (Thread.interrupted()) throw new InterruptedException();
        sequenceOut.write(buffer, 0, read);
        progress.addTaskPartDone(read);
      }
      gis.close();
      gis = null;
    } finally {
      if (gis != null) {
        try {
          gis.close();
        } catch (IOException e) {
          //ignore
        }
      }
    }
  }

  protected boolean unpackSequences(Source genome) throws IOException, InterruptedException {
    logger.log(Level.INFO, "Unpacking sequence data for " + genome +  " in \"" + genome.getPackedFile() + "\".");
    progress.setTask("Decompressing sequences for " + genome, 0, -1);
    File sequenceFile = new File(dbDir, genome.generateLocalName() + ext(genome.getSequenceAlphabet()));
    OutputStream sequenceOut = new BufferedOutputStream(new FileOutputStream(sequenceFile));
    if (isZip(genome.getPackedFile())) {
      unpackZip(genome, sequenceOut);
    } else if (isGzipTar(genome.getPackedFile())) {
      unpackTarGzip(genome, sequenceOut);
    } else { // assume a GZIPed FASTA file
      unpackGzip(genome, sequenceOut);
    }
    sequenceOut.close();
    genome.setSequenceFile(sequenceFile);
    if (!genome.getPackedFile().delete()) {
      logger.log(Level.WARNING, "Unable to delete packed sequences \"" + genome.getPackedFile() + "\"");
    }
    genome.setPackedFile(null);
    return true;
  }

  protected boolean processSequences(Source genome) throws IOException, InterruptedException {
    logger.log(Level.INFO, "Calculating background and statistics of the " +
        "sequences in the file \"" + genome.getSequenceFile() + "\"");
    progress.setTask("Calculating background and statistics for " + genome, 0, genome.getSequenceFile().length());
    String prog = new File(binDir, "fasta-get-markov").getPath();
    String seqs = genome.getSequenceFile().getName();
    String bg = seqs + ".bfile";
    File bgFile = new File(dbDir, bg);
    ProcessBuilder builder;
    builder = new ProcessBuilder(prog, "-machine", "-m", "1", seqs, bg);
    builder.directory(dbDir);
    Process process = builder.start();
    // we don't want to send anything to the process
    process.getOutputStream().close();
    // read the progress messages
    new FastaGetMarkovProgressMonitor(process.getErrorStream()).start();
    // read the summary message
    FastaGetMarkovSummaryMonitor summaryMonitor = new FastaGetMarkovSummaryMonitor(process.getInputStream());
    summaryMonitor.start();
    // wait for process to exit
    try {
      process.waitFor();
    } catch (InterruptedException e) {
      // exit ASAP
      process.destroy();
      while (true) {
        try {
          process.waitFor();
          break;
        } catch (InterruptedException e2) {
          // ignore
        }
      }
      throw e;
    }
    if (process.exitValue() != 0) {
      throw new IOException("Command (" +
          builder.toString() + ") failed with exit status " + process.exitValue() );
    }
    summaryMonitor.join();
    if (!summaryMonitor.summaryFound()) {
      throw new IOException("Expected " + prog + " to print summary statistics but none was found!");
    }
    genome.setBgFile(bgFile);
    summaryMonitor.storeSummary(genome);
    return true;
  }

  protected void recordSequences(Source genome) throws SQLException {
    logger.log(Level.INFO, "Creating database record for " + genome);
    progress.setTask("Creating database record for " + genome, 0, -1);
    Connection connection = null;
    dbLock.writeLock().lock();
    try {
      PreparedStatement ps;
      ResultSet rs;
      Long categoryId = null, listingId = null;
      connection = dataSource.getConnection();
      connection.setAutoCommit(false);
      // get or create the category
      ps = connection.prepareStatement(SELECT_CATEGORY_BY_NAME);
      ps.setString(1, genome.getCategoryName());
      rs = ps.executeQuery();
      if (rs.next()) {
        categoryId = rs.getLong(1);
      }
      rs.close();
      ps.close();
      if (categoryId == null) {
        ps = connection.prepareStatement(INSERT_CATEGORY);
        ps.setString(1, genome.getCategoryName());
        ps.executeUpdate();
        rs = ps.getGeneratedKeys();
        if (!rs.next()) throw new SQLException("Failed to get generated keys");
        categoryId = rs.getLong(1);
        rs.close();
        ps.close();
      }
      // get or create the listing
      ps = connection.prepareStatement(SELECT_LISTING_BY_NAME);
      ps.setLong(1, categoryId);
      ps.setString(2, genome.getListingName());
      rs = ps.executeQuery();
      if (rs.next()) {
        listingId = rs.getLong(1);
      }
      rs.close();
      ps.close();
      if (listingId == null) {
        ps = connection.prepareStatement(INSERT_LISTING);
        ps.setLong(1, categoryId);
        ps.setString(2, genome.getListingName());
        ps.setString(3, genome.getListingDescription());
        ps.executeUpdate();
        rs = ps.getGeneratedKeys();
        if (!rs.next()) throw new SQLException("Failed to get generated keys");
        listingId = rs.getLong(1);
        rs.close();
        ps.close();
      }
      // create the sequence file entry
      ps = connection.prepareStatement(INSERT_SEQUENCE_FILE);
      ps.setInt(1, genome.getRetrieverId());
      ps.setLong(2, listingId);
      ps.setInt(3, genome.getSequenceAlphabet().toInt());
      ps.setInt(4, genome.getSequenceEdition());
      ps.setString(5, genome.getSequenceVersion());
      ps.setString(6, genome.getSequenceDescription());
      ps.setString(7, genome.getSequenceFile().getName());
      ps.setString(8, genome.getBgFile().getName());
      ps.setLong(9, genome.getSequenceCount());
      ps.setLong(10, genome.getTotalLength());
      ps.setLong(11, genome.getMinLength());
      ps.setLong(12, genome.getMaxLength());
      ps.setDouble(13, genome.getAverageLength());
      ps.setDouble(14, genome.getStandardDeviationLength());
      ps.executeUpdate();
      ps.close();
      connection.commit();
      connection.close();
      connection = null;
    } catch (SQLException e) {
      logger.throwing("UCSCGenomeUpdater", "create_db_record", e);
      throw e;
    } finally {
      if (connection != null) {
        try { connection.rollback(); } catch (SQLException e) { /* ignore */ }
        try { connection.close(); } catch (SQLException e) { /* ignore */ }
      }
      dbLock.writeLock().unlock();
    }
  }

  public abstract void process() throws IOException, SQLException, InterruptedException;

  public Void call() throws IOException, SQLException, InterruptedException {
    progress = new Progress(multiStatus, "Sequence Processor");
    try {
      process();
    } finally {
      progress.complete();
    }
    return null;
  }

}
