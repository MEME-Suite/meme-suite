function print_memechip_doc(id, doc_type) {
  var html;
  switch (doc_type) {
    case 'results-header':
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
      `;
      document.getElementById(id).insertAdjacentHTML('beforeend', html);
      break;
    case 'results-table':
      html = `
	<table border=1>
          <tr>
	    <td>MOTIF_INDEX</td>
	    <td>MOTIF_SOURCE</td>
	    <td>MOTIF_ID</td>
	    <td>ALT_ID</td>
	    <td>CONSENSUS</td>
	    <td>WIDTH</td>
	    <td>SITES</td>
	    <td>E-VALUE</td>
	    <td>E-VALUE_SOURCE</td>
	    <td>MOST_SIMILAR_MOTIF</td>
	    <td>URL</td>
	  </tr>
        </table>
      `;
      document.getElementById(id).insertAdjacentHTML('beforeend', html);
      break;
    case 'results-description':
      html = `
        <ul>
          <li>MOTIF_INDEX -- The index of the motif in the "Motifs in MEME text format" file ('combined.meme') 
		output by MEME-ChIP.
          <li>MOTIF_SOURCE -- The name of the program that found the <i>de novo</i> motif, or the
                name of the motif file containing the known motif.
          <li>MOTIF_ID -- The primary ID of the motif.
          <li>ALT_ID -- The alternate ID of the motif.
          <li>CONSENSUS -- The ID of the <i>de novo</i> motif, or a consensus sequence
                computed from the letter frequencies in the known motif
                (as described <a href="#consensus_doc">below</a>).
          <li>WIDTH -- The width of the motif.
          <li>SITES -- The number of sites reported by the <i>de novo</i> program, or the number
                of "Total Matches" reported by CentriMo.
          <li>E-VALUE -- The statistical significance of the motif.
          <li>E-VALUE_SOURCE -- The program that reported the <i>E</i>-value.
          <li>MOST_SIMILAR_MOTIF -- The known motif most similar to this motif according to Tomtom.
          <li>URL -- A link to a description of the most similar motif or to the known motif.
        </ul>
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
