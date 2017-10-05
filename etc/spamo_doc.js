function print_spamo_doc(id, doc_type) {
  var html;
  switch (doc_type) {
    case 'results-header':
      html = `
	<p id="results_doc">
          SpaMo outputs a tab-separated values (TSV) file ('spamo.tsv') that contains one line for each motif
	  found to be significantly enriched.
	  The lines are grouped by secondary motif and sorted in order of decreasing statistical significance.
          The first line contains the (tab-separated) names of the fields.
	  Your command line is given at the end of the file in a comment line starting with the
	  character '#'.
	</p>
	<p>
	  The <a href="http://meme-suite.org/doc/spamo-output-format.html">SpaMo Results TSV Format</a> 
	  is described below. 
	</p>
      `;
      document.getElementById(id).insertAdjacentHTML('beforeend', html);
      break;
    case 'results-table':
      html = `
	<table border=1>
	  <tr>
	    <th colspan=20>Output Columns</th>
	  </tr>
	  <tr>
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
	  </tr>
	  <tr>
	    <td>prim_db</td>
	    <td>prim_id</td>
	    <td>prim_alt</td>
	    <td>prim_cons</td>
	    <td>sec_db</td>
	    <td>sec_id</td>
	    <td>sec_alt</td>
	    <td>sec_cons</td>
	    <td>trim_left</td>
	    <td>trim_right</td>
	    <td>red_db</td>
	    <td>red_id</td>
	    <td>red_alt</td>
	    <td>E-value</td>
	    <td>gap</td>
	    <td>orient</td>
	    <td>count</td>
	    <td>total</td>
	    <td>adj_p-value</td>
	    <td>p-value</td>
	  </tr>
	<table>
      `;
      document.getElementById(id).insertAdjacentHTML('beforeend', html);
      break;
    case 'results-description':
      html = `
	<p>The names and meanings of the columns are: </p>
	  <ul>
	    <li>prim_db - The name of the database (file name) that contains the primary motif.
	    <li>prim_id - A name for the primary motif that is unique in the motif database file.
	    <li>prim_alt - An alternate name of the primary motif that may be provided in the motif 
		database file.
	    <li>prim_cons - A consensus sequence computed from the primary motif 
                (as described <a href="#consensus_doc">below</a>).
	    <li>sec_db - The name of the database (file name) that contains the secondary motif.
	    <li>sec_id - A name for the motif that is unique in the motif database file.
	    <li>sec_alt - An alternate name of the secondary motif that may be provided in the 
		motif database file.
	    <li>sec_cons - A consensus sequence computed from the secondary motif
                (as described <a href="#consensus_doc">below</a>).
	    <li>trim_left - Number of positions trimmed from left of secondary motif
	    <li>trim_right - Number of positions trimmed from right of secondary motif
          </ul>  
	  <p>If the next three fields are not blank, the motif is 
	    redundant with a more significant ('parent') motif.
          </p>
          <ul>  
	    <li>red_db - The database (file name) that contains the parent motif.
	    <li>red_id - A name for the parent motif that is unique in the motif database file.
	    <li>red_alt - An alternate name of the parent motif that may be provided in the motif database file.
          </ul>  
          <ul>  
	    <li>E-value - The expected number motifs that would have least one spacing as enriched 
		as the best spacing for this secondary.  The <i>E</i>-value is the best spacing <i>p</i>-value 
		multiplied by the number of motifs in the input database(s).
	    <li>gap - The distance between the edge of the primary and the (trimmed) secondary motif.
	    <li>orient - The (combination) of quadrants for which occurrences of this spacing are combined.
	    <li>count - The number of occurrences of the secondary motif with the given spacing 
		and orientation to the primary motif.
	    <li>total - The total number of occurrences of the secondary motif within the 
		margins around the best primary motif occurrence.
	    <li>adj_p-value - The <i>p</i>-value of the gap and orientation, adjusted for nine 
		combinations of quadrants times the number of gaps tested (as controlled by the -range switch).
	    <li>p-value - The <i>p</i>-value of the gap and orientation adjusted only for the number of gaps tested.
	  </ul>
	</p>
      `;
      document.getElementById(id).insertAdjacentHTML('beforeend', html);
      break;
    case 'sequences-header':
      html = `
        <p id="sequences_doc">
	  SpaMo outputs a tab-separated values (TSV) file ('sequences.tsv') containing one line for
	  each sequence classified as 'positive' by SpaMo for each significant motif.
	  The lines are grouped by motif, and groups are separated by a line
	  starting with the character "#".
        </p>
        <p>
	  Each line in the file contains the following fields:
        </p>
      `;
      document.getElementById(id).insertAdjacentHTML('beforeend', html);
      break;
    case 'sequences-table':
      html = `
	<table border=1>
          <tr>
	    <td>motif_DB</td>
	    <td>motif_ID</td>
	    <td>seq_ID</td>
	    <td><i>label_score</i></td>
	    <td><i>class_score</i></td>
	    <td>class</td>
          </tr>
        </table>
      `;
      document.getElementById(id).insertAdjacentHTML('beforeend', html);
      break;
    case 'sequences-description':
      html = `
	  <ul>
            <li>motif_DB - the name of the sequence file</li>
	    <li>motif_ID - the ID of the motif</li> 
	    <li>seq_ID - the ID of the sequence</li>
	    <li><i>label_score</i> (either FASTA_score or PWM_score) - the value of the score used to label it as positive</li> 
	    <li><i>class_score</i> (either PWM_score or FASTA_score) - the value of the score used to classify it as positive</li> 
	    <li>class - whether the sequence is a true positive, 'tp', or a false positive, 'fp'</li>
	  <ul>
      `;
      document.getElementById(id).insertAdjacentHTML('beforeend', html);
      break;
    case 'dumpseqs-description':
      html = `
	<p id="dumpseqs_doc">
	  By specifying the options <code>--dumpseqs</code> or <code>--dumpsigs</code> 
	  you can have SpaMo create TSV (tab-separated values) files
	  describing the motif matches SpaMo used make the histograms in its HTML output.
	  The files are named 
          '<code>seqs_&lt;primary_motif&gt;_&lt;secondary_db&gt;_&lt;secondary_motif&gt;.txt</code>'.
	  The rows in each file are sorted by sequence name.  The meanings of each of the columns is
	  described in the table below.
        </p>
      `;
      document.getElementById(id).insertAdjacentHTML('beforeend', html);
      break;
    case 'dumpseqs-table':
      html = `
              <table class="dark" style="width:100%">
                <thead>
                  <tr><th>column(s)</th><th>contents</th></tr>
                </thead>
                <tbody>
                  <tr><td>1</td><td>Trimmed lowercase sequence with uppercase
                      matches</td></tr>
                  <tr><td>2</td><td>Position of the secondary match within the whole
                      sequence</td></tr>
                  <tr><td>3</td><td>Sequence fragment that the primary matched</td></tr>
                  <tr><td>4</td><td>Strand of the primary match (+/-)</td></tr>
                  <tr><td>5</td><td>Sequence fragment that the secondary matched</td></tr>
                  <tr><td>6</td><td>Strand of the secondary match (+/-)</td></tr>
                  <tr><td>7</td><td>Is the primary match on the same strand as the
                      secondary (s/o)</td></tr>
                  <tr><td>8</td><td>Is the secondary match downstream or
                      upstream (d/u)</td></tr>
                  <tr><td>9</td><td>The gap between the primary and secondary
                      matches</td></tr>
                  <tr><td>10</td><td>The name of the sequence</td></tr>
                  <tr><td>11</td><td>The <i>p</i>-value of the bin containing the match,
                      adjusted for the number of bins</td></tr>
                  <tr><th colspan="2">If the sequence names are in Genome Browser position
                  format (e.g., "chr5:36715616-36715623"), the following additional columns
                  appear:</th></tr>
                  <tr><td>12-14</td><td>Position of primary match in BED coordinates</td></tr>
                  <tr><td>15</td><td>Position of primary match in Genome Browser
                      coordinates</td></tr>
                  <tr><td>16-18</td><td>Position of secondary match in BED
                      coordinates</td></tr>
                  <tr><td>19</td><td>Position of secondary match in Genome Browser
                      coordinates</td></tr>
                </tbody>
              </table>
      `;
      document.getElementById(id).insertAdjacentHTML('beforeend', html);
      break;
  }
}
