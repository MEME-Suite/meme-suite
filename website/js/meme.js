
function meme_check() {
  var dist = $("dist");
  var minwidth = +($('minw').value);
  var maxwidth = +($('maxw').value);
  var sites_enabled = (dist.options[dist.selectedIndex].value !== "oops");
  var minsites_enabled = $('minsites_enable').checked;
  var minsites = +($('minsites').value);
  var maxsites_enabled = $('maxsites_enable').checked;
  var maxsites = +($('maxsites').value);
  if (typeof minwidth !== "number" || isNaN(minwidth) || minwidth < 2) {
    alert('Please input a whole number \u2265 2 for the MEME motif ' +
        'minimum width. A typical value would be 6.\n');
    return false;
  }
  if (typeof maxwidth !== "number" || isNaN(maxwidth) || maxwidth < 2 || maxwidth > 300) {
    alert('Please input a whole number \u2265 2 and \u2264 300 for '+
        'the MEME motif maximum width. A typical value would be 30.\n');
    return false;
  }
  if (minwidth > maxwidth) {
    alert('Please select MEME minimum and maximum motif widths where the ' +
        'minimum width is smaller or equal to the maximum width.\n');
    return false;
  }
  if (sites_enabled) {
    if (minsites_enabled) {
      if (typeof minsites !== "number" || isNaN(minsites) || minsites < 2) {
        alert('Please input a whole number \u2265 2 for the MEME motif ' +
            'minimum sites.');
        return false;
      }
    } else {// set to minimum for range test
      minsites = 2;
    }
    if (maxsites_enabled) {
      if (typeof maxsites !== "number" || isNaN(maxsites) || maxsites < 2 || maxsites > 600) {
        alert('Please input a whole number \u2265 2 and \u2264 600 for the ' +
            'MEME motif maximum sites.\n');
        return false;
      }
    } else {
      maxsites = 600;
    }
    if (minsites > maxsites) {
      alert('Please select MEME minimum and maximum motif sites where the ' +
          'minimum sites is smaller or equal to the maximum sites.\n');
      return false;
    }
  }

  return true;
}

function check() {
  "use strict";
  var nmotifs;
  if (!$('use_pasted').checked) {
    if ($('sequences').value == '') {
      alert("Please input a file of FASTA formatted sequences.\n");
      return false;
    } else if ($('sequences').fasta_error) {
      alert("Please correct errors in the file of FASTA formatted sequences.");
      return false;
    } else if ($('sequences').fasta_warning) {
      if (!confirm("There are warnings for the file of FASTA formatted sequences. Continue anyway?")) {
        return false;
      }
    }
  } else {
    if ($('pasted_sequences').value == '') {
      alert("Please input FASTA formatted sequences.\n");
      return false;
    } else if ($('pasted_sequence').fasta_error) {
      alert("Please correct errors in the input FASTA formatted sequences.");
      return false;
    } else if ($('pasted_sequence').fasta_warning) {
      if (!confirm("There are warnings for the input FASTA formatted sequences. Continue anyway?")) {
        return false;
      }
    }
  }
  if ($('discr_on').checked) {
    if (!$('use_discr_pasted').checked) {
      if ($('discr_sequences').value == '') {
        alert("Please input a control file of FASTA formatted sequences.\n");
        return false;
      } else if ($('discr_sequences').fasta_error) {
        alert("Please correct errors in the control file of FASTA formatted sequences.");
        return false;
      } else if ($('discr_sequences').fasta_warning) {
        if (!confirm("There are warnings for the control file of FASTA formatted sequences. Continue anyway?")) {
          return false;
        }
      }
    } else {
      if ($('discr_pasted_sequences').value == '') {
        alert("Please input control FASTA formatted sequences.\n");
        return false;
      } else if ($('discr_pasted_sequence').fasta_error) {
        alert("Please correct errors in the input control FASTA formatted sequences.");
        return false;
      } else if ($('discr_pasted_sequence').fasta_warning) {
        if (!confirm("There are warnings for the input control FASTA formatted sequences. Continue anyway?")) {
          return false;
        }
      }
    }
  }
  nmotifs = +($('nmotifs').value);
  if (typeof nmotifs !== "number" || isNaN(nmotifs) || nmotifs < 1) {
    alert('Please input a whole number \u2265 1 for the MEME motif count. ' +
        'A typical value would be 3.\n');
    return false;
  }
  var email = $('email').value;
  var email_confirm = $('email_confirm').value;
  if (email.indexOf("@") === -1) {
    alert("Please input an email to send the job details to.\n");
    return false;
  }
  if (email != email_confirm) {
    alert("The confirmation email does not match. Please check the email entered.\n");
    return false;
  }
  return meme_check();
}


function meme_changed() {
  if ($("norc").checked) return true;
  if ($("bfile").value != "") return true;
  if (!/^\s*6\s*$/.test($("minw").value)) return true;
  if (!/^\s*50\s*$/.test($("maxw").value)) return true;
  if ($("minsites_enable").checked) return true;
  if ($("maxsites_enable").checked) return true;
  if ($("pal").checked) return true;
  if ($("shuffle").checked) return true;
  return false;
}

function meme_reset(evt) {
  stop_evt(evt);
  if (!meme_changed()) return;
  if (!confirm("Reset the advanced options to the defaults?")) return;
  $("norc").checked = false;
  $("bfile").value = "";
  $("minw").value = 6;
  $("maxw").value = 50;
  $("sites").style.display = 'block';
  $("minsites_enable").checked = false;
  $("minsites").value = 2;
  $("minsites").disabled = true;
  $("maxsites_enable").checked = false;
  $("maxsites").value = 600;
  $("maxsites").disabled = true;
  $("pal").checked = false;
  $("shuffle").checked = false;
  toggle_class($('opts'), 'modified', false);
}

function pasted_sequences_enable(enable) {
  $('sequences').disabled = enable;
  $('pasted_sequences').style.display = (enable ? 'block' : 'none');
}

function discr_pasted_sequences_enable(enable) {
  $('discr_sequences').disabled = enable;
  $('discr_pasted_sequences').style.display = (enable ? 'block' : 'none');
}

function on_page_show() {
  pasted_sequences_enable($('use_pasted').checked);
  discr_pasted_sequences_enable($('use_discr_pasted').checked);
  toggle_class($('opts'), 'expanded', meme_changed());

  $("minsites").disabled = !$("minsites_enable").checked;
  $("maxsites").disabled = !$("maxsites_enable").checked;
  $("sites").style.display = ($('dist').value == 'oops' ? 'none' : 'block');
  $('discr_sequences_area').style.display = ($('discr_on').checked ? 'block' : 'none');

}

function on_form_submit() {
  return check();
}

function on_form_reset() {
  pos_file = $("sequences");
  pos_text = $("pasted_sequences");
  neg_file = $("discr_sequences");
  neg_text = $("discr_pasted_sequences");
  window.setTimeout(function() {
    if ("fireEvent" in pos_file) {
      pos_file.fireEvent("onchange");
    } else {
      var evt = document.createEvent("HTMLEvents");
      evt.initEvent("change", false, true);
      pos_file.dispatchEvent(evt);
    }
    if ("fireEvent" in pos_text) {
      pos_text.fireEvent("onchange");
    } else {
      var evt = document.createEvent("HTMLEvents");
      evt.initEvent("change", false, true);
      pos_text.dispatchEvent(evt);
    }
    if ("fireEvent" in neg_file) {
      neg_file.fireEvent("onchange");
    } else {
      var evt = document.createEvent("HTMLEvents");
      evt.initEvent("change", false, true);
      neg_file.dispatchEvent(evt);
    }
    if ("fireEvent" in neg_text) {
      neg_text.fireEvent("onchange");
    } else {
      var evt = document.createEvent("HTMLEvents");
      evt.initEvent("change", false, true);
      neg_text.dispatchEvent(evt);
    }
  }, 100);
  return true;
}

function on_ch_dist() {
  $("sites").style.display = ($('dist').value == 'oops' ? 'none' : 'block');
}

function on_ch_discr() {
  $('discr_sequences_area').style.display = ($('discr_on').checked ? 'block' : 'none');
}

function on_ch_bfile() {
  if (window.File && window.FileReader && window.FileList) {
    var input = $("bfile");
    if (input.files.length == 1) {
      reader = new FileReader();
      reader.onload = function(evt) {
        evt = evt || window.event;
        var info = validate_background(evt.target.result);
        if (!info.ok) {
          alert("Background file is not valid. " + 
              "Reason: " + info.reason + " on line " + info.line);
          input.value = ""; 
        } 
        //TODO check alphabet matches sequences
      };
      reader.readAsText(input.files[0]);
    }
  }
}

function setup_fasta_checks() {
  var pos_file, pos_text, pos_data, neg_file, neg_text, neg_data, handler;
  pos_file = $("sequences");
  pos_text = $("pasted_sequences");
  pos_data = {"dna": false, "protein": false, "weights": true};
  neg_file = $("discr_sequences");
  neg_text = $("discr_pasted_sequences");
  neg_data = {"dna": false, "protein": false};
  setup_fasta_debug(pos_file, pos_data);
  setup_fasta_debug(pos_text, pos_data);
  setup_fasta_debug(neg_file, neg_data); 
  setup_fasta_debug(neg_text, neg_data);
  handler = function(evt) {
    var error;
    error = evt.detail["error"];
    neg_data["dna"] = error ? false : (evt.detail["alphabet"] == FastaDB.ALPH_DNA);
    neg_data["protein"] = error ? false : (evt.detail["alphabet"] == FastaDB.ALPH_PROTEIN);
    if ("fireEvent" in neg_file) {
      neg_file.fireEvent("onchange");
    } else {
      var evt = document.createEvent("HTMLEvents");
      evt.initEvent("change", false, true);
      neg_file.dispatchEvent(evt);
    }
    if ("fireEvent" in neg_text) {
      neg_text.fireEvent("onchange");
    } else {
      var evt = document.createEvent("HTMLEvents");
      evt.initEvent("change", false, true);
      neg_text.dispatchEvent(evt);
    }
  };

  pos_file.addEventListener("FastaEndCheckEvent", handler, false);
  pos_text.addEventListener("FastaEndCheckEvent", handler, false);
}
