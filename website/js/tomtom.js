
function options_changed() {
  return false;
}

function options_reset() {

}

function on_ch_instant_run() {
  "use strict";
  $('email_section').style.display = ($('instant_run').checked ? 'none' : 'block');
}

function on_ch_motifs(e) {
  "use strict";
  var controler;
  controler = e.detail.controler;
  if (controler.get_motif_count() > 1 && $('instant_run').checked) {
    $('instant_run').checked = false;
    on_ch_instant_run();
  }
}

// anon function to avoid polluting global scope
(function() {
  "use strict";
  window.addEventListener("load", function load(evt) {
    "use strict";
    window.removeEventListener("load", load, false);
    on_ch_instant_run();
    $('instant_run').addEventListener('click', on_ch_instant_run, false);
    $('query_motifs').addEventListener('motifs_loaded', on_ch_motifs, false);
  }, false);
})();
