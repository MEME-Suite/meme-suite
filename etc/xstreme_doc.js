//
// xstreme_doc.js
//
// Function to replace the innerHTML of element "id" with the HTML indicated by "doc_type".
// Easier to read and update than the more flexible approach in shared-doc.js.
//
function print_xstreme_doc(id, doc_type) {
  var html;
  switch (doc_type) {
    case 'xstreme-results-tsv':
      html = `
        <p>
	  XSTREME outputs a tab-separated values (TSV) file ('xstreme.tsv') that
          contains one line for each motif found to be significantly enriched,
          sorted in order of decreasing statistical significance.
          The first line in the file contains the (tab-separated) names of the fields.
          Your command line is given at the end of the TSV file in a comment
          line starting with the character '#'.
          The names and meanings of each of the fields are described in the table below.
        </p>
        <table class="dark" style="width:100%" border=1>
          <tr><th>field</th><th>name</th><th>contents</th><tr>
          <tr><td>1</td><td>RANK</td><td> ` + get_xstreme_doc_text('xstreme-rank') + `</td></tr>
          <tr><td>1</td><td>CLUSTER</td><td> ` + get_xstreme_doc_text('xstreme-cluster') + `</td></tr>
          <tr><td>2</td><td>MOTIF_SOURCE</td><td> ` + get_doc_text('motif-db', 'the motif.') + `</td></tr>
          <tr><td>3</td><td>MOTIF_ID</td><td> ` + get_doc_text('motif-id') + `</td></tr>
          <tr><td>4</td><td>ALT_ID</td><td> ` + get_doc_text('motif-alt-id') + `</td></tr>
          <tr><td>5</td><td>CONSENSUS</td><td> ` + get_doc_text('motif-cons') + `</td></tr>
          <tr><td>7</td><td>WIDTH</td><td> ` + get_xstreme_doc_text('xstreme-width') + `</td><tr>
          <tr><td>6</td><td>SITES</td><td> ` + get_xstreme_doc_text('xstreme-sites') + `</td><tr>
          <tr><td>12</td><td>SIGNIFICANCE</td><td> ` + get_xstreme_doc_text('xstreme-significance') + `</td></tr>
          <tr><td>12</td><td>MOST_SIMILAR_MOTIF_SOURCE</td><td> ` + get_xstreme_doc_text('xstreme-sim_motif_source') + `</td></tr>
          <tr><td>12</td><td>MOST_SIMILAR_MOTIF</td><td> ` + get_xstreme_doc_text('xstreme-sim_motif') + `</td></tr>
          <tr><td>12</td><td>MOST_SIMILAR_MOTIF_URL</td><td> ` + get_xstreme_doc_text('xstreme-sim_motif_url') + `</td></tr>
        </table>
      `;
      document.getElementById(id).insertAdjacentHTML('beforeend', html);
      break;
  }
} // print_xstreme_doc

//
// Function to return the HTML text of a given type.
// This function can be used directly to document the output format (xx-output-format.html)
// and indirectly via print_doc_para for help pop-ups in the actual output HTML,
// to prevent duplication of documentation.
//
function get_xstreme_doc_text(doc_type, extra) {
  var html;
  if (extra == undefined) {extra = ""};

  switch (doc_type) {
    // SEA output fields
    case 'xstreme-rank':
      return(`
	The rank of the significance (<i>E</i>-value) of the motif in the sorted results.
      `);
    case 'xstreme-cluster':
      return(`
	The 'seed' motif in the cluster with the given ID number.  
	Clusters are numbered in order of the enrichment of their seed motif.
        The seed motif in a cluster is either the most enriched discovered motif,
	or, if the cluster contains no discovered motifs, the most enriched motif
	in the cluster.  Enrichment is determined by the SEA motif enrichment
	analysis program.
      `);
    case 'xstreme-width':
      return(`
	The width of the motif.
      `);
    case 'xstreme-sites':
      return(`
        The number of <b>primary</b> sequences matching the motif
	according to the motif discovery program (discovered motifs), or according to 
	the SEA enrichment analysis program (database motifs).
      `);
    case 'xstreme-significance':
      return(`
	This is the significance of the <i>ab initio</i> motif according to the particular motif
	discovery program that discovered it.  For known motifs, it is the significance according
	to the SEA motif enrichment analysis program.
	For MEME motifs, the significance is the <i>E</i>-value estimated using its "Classic" objective function,
	as is described <a href="http://localhost:8080/meme_5.3.0/doc/meme.html#classic_objfun">here</a>.
	For STREME motifs, the significance is the <i>p</i>-value estimated using either the Fisher exact test
	or the Binomial test, as is described <a href="http://localhost:8080/meme_5.3.0/doc/streme.html#significance">here</a>.
	For SEA motifs, the significance is the <i>p</i>-value estimated using either the Fisher exact test
	or the Binomial test, as is described <a href="http://localhost:8080/meme_5.3.0/doc/sea.html#significance">here</a>.
      `);
    case 'xstreme-sim_motif_source':
      return(`
	Motifs reported by a motif discovery program (MEME or STREME) are compared
	with known motifs in the motif database(s) you specified. This and the next two
	columns identify the most similar known motif to the discovered motif by
	its database name, motif ID and URL, respectively.
        Only known motifs with Tomtom similarity <i>E</i>-values of less than 1.0 to the 
	discovered motif will be shown here. 
      `);
    case 'xstreme-sim_motif':
      return(`
	The ID of the most similar motif in the motif database.
      `);
    case 'xstreme-sim_motif_url':
      return(`
	The URL of the most similar motif in the (online) motif database.
      `);
  }
} // get_xstreme_doc_text

//
// Function to replace the innerHTML of element "id" with an HTML paragraph
// containing the text for 'doc_type', which is known to function get_xstreme_doc_text.
// This function can be used in help pop-ups.
//
function print_xstreme_doc_para(id, doc_type, extra) {
  html = `<p>` + get_xstreme_doc_text(doc_type, extra) + `</p>`;
  document.getElementById(id).insertAdjacentHTML('beforeend', html);
} // print_doc_para
