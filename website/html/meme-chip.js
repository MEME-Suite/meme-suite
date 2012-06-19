
function check() {
  if (!$('use_pasted').checked) {
    if ($('sequences').value == '') {
      alert("Please input a file of FASTA formatted sequences.\n");
      return false;
    }
  } else {
    if ($('pasted_sequences').value == '') {
      alert("Please input FASTA formatted sequences.\n");
      return false;
    }
  }
  if ($('motif_db').value == 'upload') {
    if ($('db_upload').value == '') {
      alert("Please input a secondary motif file.\n");
      return false;
    }
  }
  var email = $('email').value;
  var email_confirm = $('email_confirm').value;
  if (!email.indexOf("@")) {
    alert("Please input an email to send the job details to.\n");
    return false;
  }
  if (email != email_confirm) {
    alert("The confirmation email does not match. Please check the email entered.\n");
    return false;
  }
  return true;
}

function adv_changed() {
  if ($("norc").checked) return true;
  if ($("bfile").value != "") return true;
  return false;
}

function adv_reset(evt) {
  stop_evt(evt);
  if (!adv_changed()) return;
  if (!confirm("Reset the Universal options to the defaults?")) return;
  $("norc").checked = false;
  $("bfile").value = "";
  toggle_class($('adv_opts'), 'modified', false);
}

function meme_changed() {
  var dist = $("meme_dist");
  if (dist.options[dist.selectedIndex].value != "zoops") return true;
  if (!/^\s*3\s*$/.test($("meme_nmotifs").value)) return true;
  if (!/^\s*6\s*$/.test($("meme_minw").value)) return true;
  if (!/^\s*30\s*$/.test($("meme_maxw").value)) return true;
  if ($("meme_minsites_enable").checked) return true;
  if ($("meme_maxsites_enable").checked) return true;
  if ($("meme_pal").checked) return true;
  return false;
}

function meme_reset(evt) {
  stop_evt(evt);
  if (!meme_changed()) return;
  if (!confirm("Reset the MEME options to the defaults?")) return;
  $("meme_dist").value = "zoops";
  $("meme_nmotifs").value = 3;
  $("meme_minw").value = 6;
  $("meme_maxw").value = 30;
  $("meme_sites").style.display = 'block';
  $("meme_minsites_enable").checked = false;
  $("meme_minsites").value = 2;
  $("meme_minsites").disabled = true;
  $("meme_maxsites_enable").checked = false;
  $("meme_maxsites").value = 600;
  $("meme_maxsites").disabled = true;
  $("meme_pal").checked = false;
  toggle_class($('meme_opts'), 'modified', false);
}

function dreme_changed() {
  if (!/^\s*0\.05\s*$/.test($("dreme_ethresh").value)) return true;
  if ($("dreme_nmotifs_enable").checked) return true;
  return false;
}

function dreme_reset(evt) {
  stop_evt(evt);
  if (!dreme_changed()) return;
  if (!confirm("Reset the DREME options to the defaults?")) return;
  $("dreme_ethresh").value = 0.05;
  $("dreme_nmotifs_enable").checked = false;
  $("dreme_nmotifs").value = 10;
  $("dreme_nmotifs").disabled = true;
  toggle_class($('dreme_opts'), 'modified', false);
}

function centrimo_changed() {
  if (!/^\s*5\s*$/.test($("centrimo_minscore").value)) return true;
  if ($("centrimo_maxwin_enable").checked) return true;
  if (!/^\s*10\s*$/.test($("centrimo_ethresh").value)) return true;
  return false;
}

function centrimo_reset(evt) {
  stop_evt(evt);
  if (!centrimo_changed()) return;
  if (!confirm("Reset the CentriMo options to the defaults?")) return;
  $("centrimo_minscore").value = 5;
  $("centrimo_maxwin_enable").checked = false;
  $("centrimo_maxwin").value = 200;
  $("centrimo_maxwin").disabled = true;
  $("centrimo_ethresh").value = 10;

  toggle_class($('centrimo_opts'), 'modified', false);
}

function upload_secondaries_enable(enable) {
  $('db_upload_div').style.display = (enable ? 'block' : 'none');
}

function pasted_sequences_enable(enable) {
  $('sequences').disabled = enable;
  $('pasted_sequences').style.display = (enable ? 'block' : 'none');
}

function on_page_show() {
  pasted_sequences_enable($('use_pasted').checked);
  upload_secondaries_enable($('motif_db').value == 'upload');
  toggle_class($('adv_opts'), 'expanded', adv_changed());
  toggle_class($('meme_opts'), 'expanded', meme_changed());
  toggle_class($('dreme_opts'), 'expanded', dreme_changed());
  toggle_class($('centrimo_opts'), 'expanded', centrimo_changed());

  $("meme_minsites").disabled = !$("meme_minsites_enable").checked;
  $("meme_maxsites").disabled = !$("meme_maxsites_enable").checked;
  $("meme_sites").style.display = ($('meme_dist').value == 'oops' ? 'none' : 'block');

  $("dreme_nmotifs").disabled = !$("dreme_nmotifs_enable").checked;

  $("centrimo_maxwin").disabled = !$("centrimo_maxwin_enable").checked;
}

function on_form_submit() {
  return check();
}

function on_form_reset() {
  return true;
}

function on_ch_db() {
  upload_secondaries_enable($('motif_db').value == 'upload');
}

function on_ch_dist() {
  $("meme_sites").style.display = ($('meme_dist').value == 'oops' ? 'none' : 'block');
}
