function print_centrimo_doc(id, doc_type) {
  var html;
  switch (doc_type) {
    case 'results-header':
      html = `
	<p>
          CentriMo outputs a tab-separated values (TSV) file ('centrimo.tsv') that contains one line for each 
	  region found to be significantly enriched for a motif.
	  The lines are sorted in order of decreasing statistical significance.
          The first line contains the (tab-separated) names of the fields.
          Your command line is given at the end of the file in a comment line starting with the
          character '#'.
	</p>
	<p>
	  The <a href="http://meme-suite.org/doc/centrimo-output-format.html">CentriMo Results TSV Format</a> 
	  differs depending on whether or not you provided control sequences, as described below. 
	</p>
      `;
      document.getElementById(id).insertAdjacentHTML('beforeend', html);
      break;
    case 'results-table':
      html = `
	<table border=1>
	  <tr>
	    <th>Control Sequences?</th>
	    <th colspan=21>Output Columns</th>
	  </tr>
	  <tr>
	    <th></th> 
	    <th>1</th>
	    <th>2</th>
	    <th>3</th>
	    <th>4</th>
	    <th>5</th>
	    <th>6</th>
	    <th>7</th>
	    <th>8</th>
	    <th>9</th>
	    <th>10</th>
	    <th>11</th>
	    <th>12</th>
	    <th>13 </th>
	    <th>14 </th>
	    <th>15 </th>
	    <th>16 </th>
	    <th>17 </th>
	    <th>18 </th>
	    <th>19 </th>
	    <th>20 </th>
	    <th>21 </th>
	  </tr>
	  <tr>
	    <td>NO</td>
	    <td>db_index</td>
	    <td>motif_id</td>
	    <td>motif_alt_id</td>
	    <td>consensus</td>
	    <td>E-value</td>
	    <td>adj_p-value</td>
	    <td>log_adj_p-value</td>
	    <td>bin_location</td>
	    <td>bin_width</td>
	    <td>total_width</td>
	    <td>sites_in_bin</td>
	    <td>total_sites</td>
	    <td>p_success</td>
	    <td>p-value</td>
	    <td>mult_tests</td>
	  </tr>
	  <tr>
	    <td>YES</td>
	    <td>db_index</td>
	    <td>motif_id</td>
	    <td>motif_alt_id</td>
	    <td>consensus</td>
	    <td>E-value</td>
	    <td>adj_p-value</td>
	    <td>log_adj_p-value</td>
	    <td>bin_location</td>
	    <td>bin_width</td>
	    <td>total_width</td>
	    <td>sites_in_bin</td>
	    <td>total_sites</td>
	    <td>p_success</td>
	    <td>p-value</td>
	    <td>mult_tests</td>
	    <td>neg_sites_in_bin</td>
	    <td>neg_sites</td>
	    <td>neg_adj_p-value</td>
	    <td>log_neg_adj_p-value</td>
	    <td>fisher_adj_p-value</td>
	    <td>log_fisher_adj_p-value</td>
	  </tr>
        </table>
      `;
      document.getElementById(id).insertAdjacentHTML('beforeend', html);
      break;
    case 'results-description':
      html = `
	<p>The names and meanings of the columns are:
	</p>
	  <ul>
	    <li>db_index - The index of the motif file that contains the motif.  Motif
	      files are numbered in the order the appeared in the command line.
	    <li>motif_id - A name for the motif that is unique in the motif file.
	      The name is single-quoted and preceded with '+' or '-' if you scanned separately with 
	      the reverse complement motif (using the <code>--sep</code> option).
	    <li>motif_alt_id - An alternate name of the motif that may be provided
	      in the motif file.
	    <li>consensus - A consensus sequence computed from the motif (see below).
	    <li>E-value - The expected number motifs that would have least one.
	      region as enriched for best matches to the motif as the reported region.
	      The <i>E</i>-value is the <i>p</i>-value multiplied by the number of motifs in the
	      input files(s).
	    <li>adj_p-value - The probability that any tested region would be as enriched for
	      best matches to this motif as the reported region is.
	      By default the <i>p</i>-value is calculated by using the one-tailed binomial
	      test on the number of sequences with a match to the motif
	      that have their best match in the reported region, corrected for
	      the number of regions and score thresholds tested.
	      The test assumes that the probability that the best match in a sequence
	      falls in the region is the region width divided by the
	      number of places a motif
	      can align in the sequence (sequence length minus motif width plus 1).
	      The test assumes that the probability that the best match (if any)
	      falls into a given region
	      is the same for all positive and negative sequences.
	    <li>log_adj_p-value - Log of adjusted <i>p</i>-value.
	    <li>bin_location - Location of the center of the most enriched region.
	    <li>bin_width - The width (in sequence positions) of the most enriched region.
	      A best match to the motif is counted as being in the region if the
	      center of the motif falls in the region.
	    <li>total_width - The maximum number of regions possible for this motif
              <br>&nbsp;&nbsp;
	      round(sequence_length - motif_length + 1)/2
              <br>
	    <li>sites_in_bin - The number of (positive) sequences whose best match to the motif
	      falls in the reported region.
	      Note: This number may be less than the number of
	      (positive) sequences that have a best match in the region.
	      The reason for this is that a sequence may have many matches that score
	      equally best.  If n matches have the best score in a sequence, 1/n is added to the
	      appropriate bin for each match.
	    <li>total_sites - The number of sequences containing a match to the motif
	      above the score threshold.
	    <li>p_success - The probability of a random match falling into the enriched region:
	      <br>&nbsp;&nbsp;
	      bin_width / total_width
	      <br>
	    <li>p-value - The uncorrected <i>p</i>-value before it gets adjusted for the
	      number of multiple tests to give the adjusted <i>p</i>-value.
	    <li>mult_tests - This is the number of multiple tests (n) done for this motif.
	      It was used to correct the original <i>p</i>-value of a region for
	      multiple tests using the formula:
              <br>&nbsp;&nbsp;
		p' = 1 - (1-p)^n where p is the uncorrected <i>p</i>-value.
              <br>
	      The number of multiple tests is the number of regions
	      considered times the number of score thresholds considered.
	      It depends on the motif length, sequence length, and the type of
	      optimizations being done (central enrichment, local enrichment,
	      score optimization).
	  </ul>
	<p>The following additional columns are present when you provide control sequences to CentriMo
	  (using the <code>--neg</code> option):
        </p>
	  <ul>
	    <li>neg_sites_in_bin - The number of negative sequences where the best
	      match to the motif falls in the reported region.
	      This value is rounded but the underlying value may contain
	      fractional counts.
	      Note: This number may be less than the number of negative have a
	      best match in the region.
	      The reason for this is that a sequence may have many matches that
	      score equally best.
	      If n matches have the best score in a sequence, 1/n is added to the
	      appropriate bin for each match.
	    <li>neg_sites - The number of negative sequences containing a match to the
	      motif above the minimum score threshold.
	      When score optimization is enabled the score threshold may be raised
	      higher than the minimum.
	    <li>neg_adj_pvalue - The probability that any tested region in the negative
	      sequences would be as enriched for best matches to this motif
	      according to the Binomial test.
	    <li>log_neg_adj_pvalue - Log of negative adjusted <i>p</i>-value.
	    <li>fisher_adj_pvalue - Fisher adjusted <i>p</i>-value before it gets adjusted for the
	      number of motifs in the input files(s).
	    <li>log_fisher_adj_pvalue - Log of Fisher adjusted <i>p</i>-value.
	  </ul>
      `;
      document.getElementById(id).insertAdjacentHTML('beforeend', html);
      break;
    case 'sites-header':
      html = `
	<p>
          CentriMo outputs a text file ('site_counts.txt') that contains,
	  for each motif, pairs of values (bin_position, site_count),
	  or triples of values (bin_position, site_count, neg_site_count) if
	  you provided control sequences to CentriMo.
	  This data can be used to plot the density of motif best matches (sites)
	  along the input sequences.  Fractional counts are possible if multiple (n)
	  bins contain the best match for a given sequence, with each bin  
	  receiving an incremental count of 1/n. 
	</p>
	<p>
	  The data for each motif begins with a header line with the format:
	  <br>&nbsp&nbsp
		DB &lt;db_number&gt; MOTIF &lt;id&gt; &lt;alt&gt;
	  </br>
	  where &lt;id&gt; and &lt;alt&gt; are as described above.
	  The following lines (up to the next header line) 
	  each contain a single value-pair or value-triple for the motif
	  named in the header line.
	</p>
      `;
      document.getElementById(id).insertAdjacentHTML('beforeend', html);
      break;
  }
}
