
function options_changed() {
  return false;
}

function options_reset() {

}

function on_ch_instant_run() {
  "use strict";
  var email_div, instant_run_opt;
  email_div = $('email_section');
  instant_run_opt = $('instant_run');
  if (email_div != null && instant_run_opt != null) {
    email_div.style.display = (instant_run_opt.checked ? 'none' : 'block');
  }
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

function show_processing() {
  "use strict";
  var elem;
  elem = $('instant_run');
  if (elem != null && elem.checked) {
    $('grey_out_page').style.display = 'block';
  }
}

function hide_processing() {
  $('grey_out_page').style.display = 'none';
}

// anon function to avoid polluting global scope
(function() {
  "use strict";
  window.addEventListener("load", function load(evt) {
    "use strict";
    var elem;
    window.removeEventListener("load", load, false);
    on_ch_instant_run();
    if ((elem = $('instant_run')) != null) elem.addEventListener('click', on_ch_instant_run, false);
    if ((elem = $('query_motifs')) != null) elem.addEventListener('motifs_loaded', on_ch_motifs, false);
    $('tomtom_form').addEventListener('submit', show_processing, false);
    window.addEventListener('pageshow', hide_processing, false);
  }, false);
})();
