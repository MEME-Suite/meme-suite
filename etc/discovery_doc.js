//
// discovery_doc.js
// Documentation common to motif discovery tools.
//

//
// Function to return the HTML text of a given type.
// This function can be used directly to document the output format (xx-output-format.html)
// and indirectly via print_doc_para for help pop-ups in the actual output HTML,
// to prevent duplication of documentation.
//
function get_discovery_doc_text(doc_type, url, extra) {
  if (extra == undefined) {extra = ""};

  switch (doc_type) {
    case 'motif_logo':
      return(`
	<p>The sequence logo of the motif.
	  The rules for construction logos are given in
	  the <i>Description</i> section of the documentation for the MEME Suite utility
          <a href="` + url + `/doc/ceqlogo.html#description">ceqlogo</a>.
	</p>
      `);
    case 'motif_rc_logo':
      return(`
	<p>The sequence logo of the reverse complement motif.
	  The rules for construction logos are given in
	  the <i>Description</i> section of the documentation for the MEME Suite utility
          <a href="` + url + `/doc/ceqlogo.html#description">ceqlogo</a>.
	</p>
      `);
    case 'more':
      return(`
	<p>Click on the blue symbol below to reveal detailed information about the motif.
        </p>
      `);
    case 'submit_dl':
      return(`
	<p>Click on the blue symbol below to reveal options allowing you
	  to submit this motif to another MEME Suite motif analysis program, to download this
	  motif in various text formats, or to download a sequence "logo" of
	  this motif PNG or EPS format.</p>
	  <h5>Supported Programs</h5>
	  <dl>
	    <dt>Tomtom</dt>
	    <dd>Tomtom is a tool for searching for similar known motifs.
	      [<a href="` + url + `/doc/tomtom.html?man_type=web">manual</a>]</dd>
	    <dt>MAST</dt>
	    <dd>MAST is a tool for searching biological sequence databases for
	      sequences that contain one or more of a group of known motifs.
	      [<a href="` + url + `/doc/mast.html?man_type=web">manual</a>]</dd>
	    <dt>FIMO</dt>
	    <dd>FIMO is a tool for searching biological sequence databases for
	      sequences that contain one or more known motifs.
	      [<a href="` + url + `/doc/fimo.html?man_type=web">manual</a>]</dd>
	    <dt>GOMo</dt>
	    <dd>GOMo is a tool for identifying possible roles (Gene Ontology
	      terms) for DNA binding motifs.
	      [<a href="` + url + `/doc/gomo.html?man_type=web">manual</a>]</dd>
	    <dt>SpaMo</dt>
	    <dd>SpaMo is a tool for inferring possible transcription factor
	      complexes by finding motifs with enriched spacings.
	      [<a href="` + url + `/doc/spamo.html?man_type=web">manual</a>]</dd>
	  </dl>
      `);
  }
} // get_discovery_doc_text

//
// Function to replace the innerHTML of element "id" with an HTML paragraph
// containing the text for 'doc_type', which is known to function get_discovery_doc_text.
// This function can be used in help pop-ups.
//
function print_discovery_doc_para(id, doc_type, url, extra) {
  html = `<p>` + get_discovery_doc_text(doc_type, url, extra) + `</p>`;
  document.getElementById(id).insertAdjacentHTML('beforeend', html);
} // print_discovery_doc_para
