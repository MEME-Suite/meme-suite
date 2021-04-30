package au.edu.uq.imb.memesuite.io.fasta;

import java.io.BufferedReader;
import java.io.File;
import java.io.FileReader;
import java.io.IOException;
import java.util.ArrayList;
import java.util.List;


public class FastaIndexParser {

  public ArrayList<FastaIndexEntry> parse(String indexFile) throws IOException {
    
    ArrayList<FastaIndexEntry> index = new ArrayList<FastaIndexEntry>();

    try (BufferedReader br = new BufferedReader(new FileReader(indexFile))) {
      String line;
      while ((line = br.readLine()) != null) {
        if (line.charAt(0) == '#') {
          continue;
        }
        String[] values = line.split("\t");
        if (values.length != 5) {
          throw new IOException("Invalid FASTA index file: should have five fields on each line.");
        }
        String name = values[0];
        Integer length;
        try {
          length = Integer.parseInt(values[1]);
        } catch (NumberFormatException e) {
          throw new IOException("Invalid FASTA index file: 2nd field (length) must be an integer.");
        }
        FastaIndexEntry entry = new FastaIndexEntry(name, length);
        index.add(entry);
      }
    }
    return index;
  }
}
