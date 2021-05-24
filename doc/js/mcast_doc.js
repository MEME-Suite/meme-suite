//
// ame_doc.js
//
// Function to replace the innerHTML of element "id" with the HTML indicated by "doc_type".
// Easier to read and update than the more flexible approach in shared-doc.js.
//
function print_ame_doc(id, doc_type) 
  var html;
  switch (doc_type) {
    case 'ame-tsv-description'


//
// Function to return the HTML text of a given type.
// This function can be used directly to document the output format (xx-output-format.html)
// and indirectly via print_doc_para for help pop-ups in the actual output HTML,
// to prevent duplication of documentation.
//
function get_ame_doc_text(doc_type, extra) 
  var html;
  if (extra == undefined) {extra = ""};

  switch (doc_type) {

//
// Function to replace the innerHTML of element "id" with an HTML paragraph
// containing the text for 'doc_type', which is known to function get_ame_doc_text.
// This function can be used in help pop-ups.
//
function print_ame_doc_para(id, doc_type, extra) {
  html = `<p>` + get_ame_doc_text(doc_type, extra) + `</p>`;
  document.getElementById(id).insertAdjacentHTML('beforeend', html);
} // print_ame_doc_para
