//
// sea_doc.js
//
// Function to replace the innerHTML of element "id" with the HTML indicated by "doc_type".
// Easier to read and update than the more flexible approach in shared-doc.js.
//
function print_sea_doc(id, doc_type) {
  var html;
  switch (doc_type) {
    case 'sea-tsv-description':
      html = `
        <p>
          SEA outputs a tab-separated values (TSV) file ('sea.tsv') that
          contains one line for each motif found to be significantly enriched,
          sorted in order of decreasing statistical significance.
          The first line in the file contains the (tab-separated) names of the fields.
          Your command line is given at the end of the TSV file in a comment
          line starting with the character '#'.
          The names and meanings of each of the fields are described in the table below.
        </p>
        <table class="dark" style="width:100%" border=1>
          <tr><th>field</th><th>name</th><th>contents</th><tr>
          <tr><td>1</td><td>RANK</td><td> ` + get_sea_doc_text('sea-rank') + `</td></tr>
          <tr><td>2</td><td>DB</td><td> ` + get_doc_text('motif-db', 'the motif.') + `</td></tr>
          <tr><td>3</td><td>ID</td><td> ` + get_doc_text('motif-id') + `</td></tr>
          <tr><td>4</td><td>ALT_ID</td><td> ` + get_doc_text('motif-alt-id') + `</td></tr>
          <tr><td>5</td><td>CONSENSUS</td><td> ` + get_doc_text('motif-cons') + `</td></tr>
          <tr><td>6</td><td>TP</td><td> ` + get_sea_doc_text('sea-tp') + `</td><tr>
          <tr><td>7</td><td>TP%</td><td> ` + get_sea_doc_text('sea-tp%') + `</td><tr>
          <tr><td>8</td><td>FP</td><td> ` + get_sea_doc_text('sea-fp') + `</td><tr>
          <tr><td>9</td><td>FP%</td><td> ` + get_sea_doc_text('sea-fp%') + `</td><tr>
          <tr><td>10</td><td>ENR_RATIO</td><td> ` + get_sea_doc_text('sea-enr_ratio') + `</td><tr>
          <tr><td>11</td><td>SCORE_THR</td><td> ` + get_sea_doc_text('sea-score_thr') + `</td><tr>
          <tr><td>12</td><td>PVALUE</td><td> ` + get_sea_doc_text('sea-pvalue') + `</td></tr>
          <tr><td>13</td><td>LOG10_PVALUE</td><td> ` + get_sea_doc_text('sea-log10_pvalue') + `</td></tr>
          <tr><td>14</td><td>ADJ_PVALUE</td> <td> ` + get_sea_doc_text('sea-adj_pvalue') + `</td></tr>
          <tr><td>15</td><td>LOG10_ADJ_PVALUE</td> <td> ` + get_sea_doc_text('sea-log10_adj_pvalue') + `</td></tr>
          <tr><td>16</td><td>EVALUE</td> <td> ` + get_sea_doc_text('sea-evalue') + `</td></tr>
          <tr><td>17</td><td>LOG10_EVALUE</td><td> ` + get_sea_doc_text('sea-log10_evalue') + `</td></tr>
        </table>
      `;
      document.getElementById(id).insertAdjacentHTML('beforeend', html);
      break;
  }
} // print_sea_doc

//
// Function to return the HTML text of a given type.
// This function can be used directly to document the output format (xx-output-format.html)
// and indirectly via print_doc_para for help pop-ups in the actual output HTML,
// to prevent duplication of documentation.
//
function get_sea_doc_text(doc_type, extra) {
  var html;
  if (extra == undefined) {extra = ""};

  switch (doc_type) {
    // SEA output fields
    case 'sea-rank':
      return(`
	The rank of the significance (<i>E</i>-value) of the motif in the sorted results.
      `);
    case 'sea-tp':
      return(`
        The number of <b>primary</b> sequences matching the motif / the
        number of primary sequences (the percentage of primary sequences
        matching the motif).
        <br>
        A sequence is said to match the motif if some position
        within it has match score greater than or equal to
        the optimal threshold (Score Threshold).
      `);
    case 'sea-tp%':
      return(`
	The percentage of primary sequences matching the motif with 
	scores greater than or equal to the optimal match score threshold.
      `);
    case 'sea-fp':
      return(`
	The number of <b>control</b> sequences matching the motif / the
        number of control sequences (the percentage of control sequences
        matching the motif).
        <br>
        A sequence is said to match the motif if some position
        within it has match score greater than or equal to
        the optimal threshold (Score Threshold).
      `);
    case 'sea-fp%':
      return(`
	The percentage of control sequences matching the motif with
	scores greater than or equal to the optimal match score threshold.
      `);
    case 'sea-enr_ratio':
      return(`
        The relative enrichment ratio of the motif in the primary vs. control sequences, defined as
        (TP/NPOS) / (FP/NNEG), where NPOS is the numbr of primary sequences in the input, and NNEG is the
        number of control sequences in the input. If FP is zero, the value of ratio is shown as 'inf'.
      `);
    case 'sea-score_thr':
      return(`
	The match score threshold giving the optimal <i>p</i>-value.
        This is the score threshold used by SEA to determine the values of "TP" and "FP".
      `);
    case 'sea-pvalue':
      return(`
        The optimal enrichment <i>p</i>-value of the motif according to the statistical test;
        not adjusted for multiple tests.
      `);
    case 'sea-log10_pvalue':
      return(`
	The base-10 logarithm of PVALUE.
      `);
    case 'sea-adj_pvalue':
      return(`
        The optimal enrichment <i>p</i>-value of the motif according to the statistical test,
        adjusted for multiple tests using a Bonferroni correction. ` + extra + `
        If the best <i>p</i>-value is <i>p</i> before adjustment,
        and the number of multiple tests is <i>n</i>, then the adjusted
        <i>p</i>-value is <br>&nbsp;&nbsp;&nbsp;&nbsp; 1 - (1-<i>p</i>)<i><sup>n</sup></i>. 
	<br>
	(The number of multiple tests is the number of match score thresholds tested.)
     `);
    case 'sea-log10_adj_pvalue':
      return(`
	The base-10 logarithm of ADJ_PVALUE.
      `);
    case 'sea-evalue':
      return(`
        The expected number of random motifs that would be as enriched in the
        (primary) sequences as this one.  The <i>E</i>-value is the adjusted <i>p</i>-value
        multiplied by the number of motifs in the motif file(s).
      `);
    case 'sea-log10_evalue':
      return(`
	The base-10 logarithm of EVALUE.
      `);
  }
} // get_sea_doc_text

//
// Function to replace the innerHTML of element "id" with an HTML paragraph
// containing the text for 'doc_type', which is known to function get_sea_doc_text.
// This function can be used in help pop-ups.
//
function print_sea_doc_para(id, doc_type, extra) {
  html = `<p>` + get_sea_doc_text(doc_type, extra) + `</p>`;
  document.getElementById(id).insertAdjacentHTML('beforeend', html);
} // print_doc_para
