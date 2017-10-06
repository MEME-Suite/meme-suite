function print_memechip_doc(id, doc_type) {
  var html;
  switch (doc_type) {
    case 'meme-chip-results-tsv':
      html = `
	<p>
          MEME-ChIP outputs a tab-separated values (TSV) file ('summary.tsv') that 
	  contains one line for each motif found by MEME-ChIP.
	  The lines are sorted in order of decreasing statistical significance.
	  The first line contains the (tab-separated) names of the fields.
	  Your command line is given at the end of the file in a comment line starting with the
	  character '#'.
	</p>
	<p>
          The names and meanings of the fields in the 
	  <a href="http://meme-suite.org/doc/meme-chip-output-format.html">MEME-ChIP Results Summary TSV Format</a> 
	  are described below. 
	</p>
          <tr> <td>1</td> <td>MOTIF_INDEX<td> </td>The index of the motif in the "Motifs in MEME text format" file ('combined.meme') 
		output by MEME-ChIP.</td> </tr>
          <tr> <td>1</td> <td>MOTIF_SOURCE<td> </td>The name of the program that found the <i>de novo</i> motif, or the
                name of the motif file containing the known motif.</td> </tr>
          <tr> <td>1</td> <td>MOTIF_ID<td> </td>The primary ID of the motif.</td> </tr>
          <tr> <td>1</td> <td>ALT_ID<td> </td>The alternate ID of the motif.</td> </tr>
          <tr> <td>1</td> <td>CONSENSUS<td> </td>The ID of the <i>de novo</i> motif, or a consensus sequence
                computed from the letter frequencies in the known motif
                (as described <a href="#consensus_doc">below</a>).</td> </tr>
          <tr> <td>1</td> <td>WIDTH<td> </td>The width of the motif.</td> </tr>
          <tr> <td>1</td> <td>SITES<td> </td>The number of sites reported by the <i>de novo</i> program, or the number
                of "Total Matches" reported by CentriMo.</td> </tr>
          <tr> <td>1</td> <td>E-VALUE<td> </td>The statistical significance of the motif.</td> </tr>
          <tr> <td>1</td> <td>E-VALUE_SOURCE<td> </td>The program that reported the <i>E</i>-value.</td> </tr>
          <tr> <td>1</td> <td>MOST_SIMILAR_MOTIF<td> </td>The known motif most similar to this motif according to Tomtom.</td> </tr>
          <tr> <td>1</td> <td>URL<td> </td>A link to a description of the most similar motif or to the known motif.</td> </tr>
        </table>
      `;
      document.getElementById(id).insertAdjacentHTML('beforeend', html);
      break;
    case 'combined-motifs':
      html = `
        <p>
          MEME-ChIP outputs a text file ('combined.meme') containing all the significant 
	  motifs found by MEME-ChIP.
          The motifs are in <a href="http://meme-suite.org/doc/meme-format.html">Minimal MEME Motif format</a>, 
	  and their IDs correspond to the motif indices given in the "Summary in TSV Format" file
	  ('summary.tsv').
        </p>
        </p>
          <b>Note:</b> The 'nsites=' and 'E=' fields in the motif headers are only
          relevant for the MEME and DREME motifs.  For known motifs, those values do
          not refer to the number of sites in the input sequences.
        </p>
      `;
      document.getElementById(id).insertAdjacentHTML('beforeend', html);
      break;
  }
}
