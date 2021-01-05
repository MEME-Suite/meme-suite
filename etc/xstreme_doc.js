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
          <tr><td>2</td><td>SOURCE</td><td> ` + get_doc_text('motif-db', 'the motif.') + `</td></tr>
          <tr><td>3</td><td>ID</td><td> ` + get_doc_text('motif-id') + `</td></tr>
          <tr><td>4</td><td>ALT_ID</td><td> ` + get_doc_text('motif-alt-id') + `</td></tr>
          <tr><td>5</td><td>CONSENSUS</td><td> ` + get_doc_text('motif-cons') + `</td></tr>
          <tr><td>7</td><td>WIDTH</td><td> ` + get_xstreme_doc_text('xstreme-width') + `</td><tr>
          <tr><td>6</td><td>SITES</td><td> ` + get_xstreme_doc_text('xstreme-sites') + `</td><tr>
          <tr><td>12</td><td>SIGNIFICANCE</td><td> ` + get_xstreme_doc_text('xstreme-significance') + `</td></tr>
          <tr><td>12</td><td>SIM_SOURCE</td><td> ` + get_xstreme_doc_text('xstreme-sim_motif_source') + `</td></tr>
          <tr><td>12</td><td>SIM_MOTIF</td><td> ` + get_xstreme_doc_text('xstreme-sim_motif') + `</td></tr>
          <tr><td>12</td><td>SIM_URL</td><td> ` + get_xstreme_doc_text('xstreme-sim_motif_url') + `</td></tr>
        </table>
      `;
      document.getElementById(id).insertAdjacentHTML('beforeend', html);
      break;

    case 'xstreme-nonredundant-motifs':
      html = `
        <p>
          XSTREME outputs a text file ('xstreme.txt') containing the 'seed' motif from
          each cluster of similar (redundant) motifs. `
          + get_xstreme_doc_text('xstreme-seed') + 
          `The motifs are in <a href="` + site_url + `/doc/meme-format.html">Minimal MEME Motif format</a>.
        </p>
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
    case 'xstreme-seed':
      return(`
        (The seed motif in a cluster is either the most enriched <b>discovered</b> motif,
	or, if the cluster contains no discovered motifs, the most enriched <b>known</b> motif
	in the cluster. Enrichment is determined by the SEA motif enrichment analysis program.)
      `);
    case 'xstreme-rank':
      return(`
	The rank of the significance (<i>E</i>-value) of the motif in the sorted results` + extra + `.
	<b>Note: </b>Do <b>not</b> treat the <i>E</i>-values reported by SEA for <b>discovered</b>
	   motifs as true measures of statistical significance.  Since the motifs discovered by MEME
	   and STREME are based on the input sequences, the SEA <i>E</i>-values for them will be
	   strongly biased.
      `);
    case 'xstreme-cluster':
      return(`
	The 'seed' motif in the cluster with the given ID number.  
	Clusters are numbered in order of the enrichment of their seed motif. `
        +
        get_xstreme_doc_text('xstreme-seed')
      );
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
	Motifs discovered by a motif discovery program (MEME or STREME) are compared
	with known motifs in the motif database(s) you specified. This column and the next two
	columns identify the <b>most similar</b> known motif to the discovered motif. 
	This column gives the similar motif's database name, and the next two columns
	give its motif ID and its URL, respectively.
        Only known motifs with Tomtom similarity <i>E</i>-values of less than 1.0 to the 
	discovered motif will be shown here. 
      `);
    case 'xstreme-sim_motif':
      return(`
	The ID of the <b>most similar</b> known motif in the motif database.
      `);
    case 'xstreme-sim_motif_url':
      return(`
	The URL of the <b>most similar</b> known motif in the (online) motif database.
      `);
    case 'xstreme-source':
      return(`
	<p>For <i>ab initio</i> discovered motifs, this is the name of the motif linked
	  to it in the output of the motif discovery program, followed by the name of that program.
	</p>
	<p>
	  For known motifs, this is the identifier of the motif linked to it in the
	  output of the SEA motif enrichment analysis program, followed by the name of the motif database.
	</p>
      `);
    case 'xstreme-sim_motif_url':
      return(`
      `);
    case 'xstreme-sim_known_motifs':
      return(`
	Motifs <b>discovered</b> by a motif discovery program (MEME or STREME) are compared
	with known motifs in the motif database(s) you specified. This column
	lists the (up to) three most similar motifs. Only known motifs with
	Tomtom similarity <i>E</i>-values of less than 1.0 to the discovered motif will
	be shown here. Clicking any of these links will show the Tomtom results
	where all the motif alignments can be viewed.</p>
	<p>For <b>known</b> motifs reported by the SEA motif enrichment program this
	columns gives the motif's name linked to the motif's entry on a database website, if one 
	is was given in the motif database file you input to XSTREME.</p>
      `);
    case 'xstreme-show_clustered':
      return(`
	<p>Clicking here will show you all the motifs found by motif discovery or
	motif enrichment analysis that are significantly similar to the reported
	motif.</p>
	<p>The additional motifs are shown aligned with the reported motif,
	sorted in order of significance according to the SEA motif enrichment
	analysis program.</p>
	<p>To cluster the motifs XSTREME does the following:</p>
	<ol>
	  <li>Start with no groups and all significant reported motifs.</li>
	  <li>Run Tomtom with all significant reported motifs to determine
	  pairwise similarity.</li>
	  <li>Group Highly Similar Motifs---
	  <div style="padding-left: 10px;">
	    While ungrouped motifs:
	    <div style="padding-left: 10px;">
	      Select most significant ungrouped motif.
	      <div style="border: 1px solid gray; color: gray">
		This is called the 'seed' motif for the group and we will call the
		<i>E</i>-value of its seed motif the group's "significance".
	      </div>
	      Form a new group from the seed motif and all other motifs that
	      are not yet in a group and who are strongly similar to the seed
	      motif (default: Tomtom <i>E</i>-value &le; 0.05).
	    </div>
	  </div>
	  </li>
	  <li>Merge Groups---
	  <div style="padding-left: 10px">
	    For each group (most significant to least significant), merge it with
	    any less significant group if all of its motifs are weakly similar to
	    the first group's seed motif (default: Tomtom <i>E</i>-value &le; 0.1).
	  </div>
	  </li>
	</ol>
      `);
    case 'xstreme-fimo_sites':
      return(`
      <p>The motif scanning program FIMO is used to predict motif sites in your
        primary sequences.  Predictions are only made for the 'seed' motif
	in each cluster, and only if it is a <b>discovered</b> motif. `
        + get_xstreme_doc_text('xstreme-seed') + 
        `The predicted sites are output in <a href=http://gmod.org/wiki/GFF3>GFF3</a>
        format.
      </p>
      <p>
        If your primary sequences have FASTA headers following
        the UCSC style ("chromosome":"start"-"end"),
        and the chromosome names are in UCSC (not ENSEMBL) format,
        the GFF3 output will be suitable for uploading to the UCSC Genome Browser
        as a custom track.
      </p>
      `);
    case 'xstreme-citation':
      return(extra + ` 
	<span class="citation">
          Charles E. Grant and Timothy L. Bailey, "XSTREME: motif discovery and enrichment analysis",
          <i>FIXME</i>, 2021.
	  <a href="FIXME">[full text]</a>
        </span>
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
