"use strict";

function update_selected_db(container, button, data) {
  var i, version, alphabet, active;
  // make sure the button we clicked is the active one
  if (!/\bactive\b/.test(button.className)) {
    active = container.querySelector("div.button.active." + (/\bversion\b/.test(button.className) ? "version" : "alphabet"));
    if (active != null) toggle_class(active, "active", false);
    toggle_class(button, "active", true);
  }
  var version_buttons = container.querySelectorAll("div.button.version");
  var alphabet_buttons = container.querySelectorAll("div.button.alphabet");
  if (/\bversion\b/.test(button.className)) {
    version = data.versions[button.getAttribute("data-version")];
    // see if we can use the currently selected alphabet
    var active = container.querySelector("div.button.alphabet.active");
    if (active != null) {
      alphabet = active.getAttribute("data-alphabet");
      if (version.sequences[alphabet] == null) {
        // can not use this alphabet, so deselect it
        toggle_class(active, "active", false);
        active = null;
      }
    }
    if (active == null) {
      // try the other buttons
      for (i = 0; i < alphabet_buttons.length; i++) {
        active = alphabet_buttons[i];
        alphabet = active.getAttribute("data-alphabet");
        if (version.sequences[alphabet] != null) {
          toggle_class(active, "active", true);
          break;
        }
      }
    }
  } else {
    alphabet = button.getAttribute("data-alphabet");
    // see if we can use the currently selected version
    var active = container.querySelector("div.button.version.active");
    if (active != null) {
      version = data.versions[active.getAttribute("data-version")];
      if (version.sequences[alphabet] == null) {
        // can not use this alphabet, so deselect it
        toggle_class(active, "active", false);
        active = null;
      }
    }
    if (active == null) {
      // try the other buttons
      for (i = 0; i < version_buttons.length; i++) {
        active = version_buttons[i];
        version = data.versions[active.getAttribute("data-version")];
        if (version.sequences[alphabet] != null) {
          toggle_class(active, "active", true);
          break;
        }
      }
    }
  }
  var btn, ver, alph;
  for (i = 0; i < version_buttons.length; i++) {
    btn = version_buttons[i];
    ver = data.versions[btn.getAttribute("data-version")];
    toggle_class(btn, "deactivated", (ver.sequences[alphabet] == null));
  }
  for (i = 0; i < alphabet_buttons.length; i++) {
    btn = alphabet_buttons[i];
    alph = btn.getAttribute("data-alphabet");
    toggle_class(btn, "deactivated", (version.sequences[alph] == null));
  }
  container.querySelector("div.out").innerHTML = version.sequences[alphabet].description;
}

function make_version_info(container, data) {
  var i, j, version, alph, file, btn, out;
  var make_db_handler = function(container, button, data) {
    return function (evt) {
      update_selected_db(container, button, data);
    };
  }
  // clear the container
  container.innerHTML = "";
  var overview = document.createElement("p");
  overview.innerHTML = data.description;
  container.appendChild(overview);
  var hdr = document.createElement("h5");
  hdr.appendChild(document.createTextNode("Versions: "));
  container.appendChild(hdr);
  for (i = 0; i < data.versions.length; i++) {
    version = data.versions[i];
    btn = document.createElement("div");
    btn.className = "button version";
    btn.setAttribute("data-version", i);
    btn.appendChild(document.createTextNode(version.name));
    btn.addEventListener("click", make_db_handler(container, btn, data), false);
    container.appendChild(btn);
  }
  hdr = document.createElement("h5");
  hdr.appendChild(document.createTextNode("\u00A0\u00A0Alphabets: "));
  container.appendChild(hdr);
  var has_active = false;
  for (i = 0; i < data.alphabets.length; i++) {
    alph = AlphStd[data.alphabets[i]];
    btn = document.createElement("div");
    btn.className = "button alphabet";
    btn.setAttribute("data-alphabet", data.alphabets[i]);
    btn.appendChild(document.createTextNode(alph.get_alphabet_name()));
    btn.addEventListener("click", make_db_handler(container, btn, data), false);
    container.appendChild(btn);
  }
  out = document.createElement("div");
  out.className = "out";
  container.appendChild(out);
  update_selected_db(container, container.querySelector("div.button.version"), data);
}

function load_versions(container, listing_id) {
  "use strict";
  // now send the request
  var url = "sequences?listing=" + listing_id;
  var request = new XMLHttpRequest();
  request.addEventListener("load", function(evt) {
    make_version_info(container, JSON.parse(request.responseText));
  }, false);
  request.open("GET", url, true);
  request.send();
}

function toggle_listing(listing, button) {
  toggle_class(button, 'expanded');
  if (!/\bloading\b/.test(listing.className)) {
    listing.className += " loading";
    var container = listing.querySelector(".info");
    load_versions(container, listing.getAttribute("data-id"));
  }
}

function create_listing(id, name) {
  var listing = document.createElement("div");
  listing.className = "listing";
  listing.setAttribute("data-id", id);
  var button = document.createElement("div");
  button.className = "btn";
  var heading = document.createElement("h4");
  heading.appendChild(document.createTextNode(name));
  button.appendChild(heading);
  button.appendChild(document.createTextNode("\u2002"));
  var more = document.createElement("span");
  more.className = "collapsed";
  more.appendChild(document.createTextNode("..."));
  button.appendChild(more);
  var less = document.createElement("span");
  less.className = "expanded";
  less.appendChild(document.createTextNode("\u25BC"));
  button.appendChild(less);
  listing.appendChild(button);
  var info = document.createElement("div");
  info.className = "info subcontent";
  info.appendChild(document.createTextNode("loading..."));
  listing.appendChild(info);
  button.addEventListener("click", function (evt) {
    toggle_listing(listing, button);
  }, false);
  button.addEventListener("keypress", function(evt) {
    if (evt.which == 32 || evt.keyCode == 32) {
      toggle_listing(listing, button);
    }
  }, false);
  return listing;
}

function load_listings(container, category_id) {
  "use strict";
  // now send the request
  var url = "sequences?category=" + category_id;
  var request = new XMLHttpRequest();
  request.addEventListener("load", function(evt) {
    var listings, listing, i;
    var data = JSON.parse(request.responseText);
    // clear the container
    container.innerHTML = "";
    // add the other options
    for (i = 0; i < data.listings.length; i++) {
      listing = data.listings[i];
      container.appendChild(create_listing(listing.id, listing.name));
    }
    // re-enable the list
  }, false);
  request.open("GET", url, true);
  request.send();

}

function toggle_category(category, button) {
  toggle_class(button, 'expanded');
  if (!/\bloading\b/.test(category.className)) {
    category.className += " loading";
    var container = category.querySelector(".info");
    load_listings(container, category.getAttribute("data-id"));
  }
}


