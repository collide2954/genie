// The scripts of the genie site. Each part works on the elements of its page and does nothing
// on other pages. The pages work without this script.
(function () {
  "use strict";

  var dark = window.matchMedia("(prefers-color-scheme: dark)");
  var still = window.matchMedia("(prefers-reduced-motion: reduce)");

  // A clip has a video for the light look and one for the dark look. The video in the look of the
  // system loads when it comes near the screen, and plays only while it is on the screen. With
  // reduced motion, the clips get their controls and the last frame as the poster.
  function clips() {
    var videos = document.querySelectorAll("video[data-clip]");
    if (!videos.length) return;
    function choose(video) {
      var look = dark.matches ? "dark" : "light";
      if (video.dataset.look === look) return;
      video.dataset.look = look;
      var name = video.dataset.clip;
      video.poster = "clips/" + name + "-" + look + ".webp";
      video.src = "clips/" + name + "-" + look + ".mp4";
    }
    function play(video) {
      var playing = video.play();
      if (playing && playing.catch) playing.catch(function () {});
    }
    var watcher = null;
    if (!still.matches && "IntersectionObserver" in window) {
      watcher = new IntersectionObserver(function (entries) {
        entries.forEach(function (entry) {
          var video = entry.target;
          if (entry.isIntersecting) {
            choose(video);
            play(video);
          } else if (!video.paused) {
            video.pause();
          }
        });
      }, { threshold: 0.25, rootMargin: "120px 0px" });
    }
    videos.forEach(function (video) {
      if (watcher) {
        video.removeAttribute("controls");
        watcher.observe(video);
        video.addEventListener("click", function () {
          if (video.paused) play(video); else video.pause();
        });
      } else {
        choose(video);
        video.controls = true;
      }
    });
    dark.addEventListener("change", function () {
      videos.forEach(function (video) {
        if (!video.dataset.look) return;
        var playing = !video.paused;
        choose(video);
        if (playing) play(video);
      });
    });
  }

  // The links of the download table go to the packages of the latest GitHub release, with
  // their names and sizes.
  function packages() {
    var links = document.querySelectorAll("a[data-package]");
    if (!links.length || !window.fetch) return;
    fetch("https://api.github.com/repos/collide2954/genie/releases/latest")
      .then(function (answer) { return answer.ok ? answer.json() : Promise.reject(); })
      .then(function (release) {
        var assets = release.assets || [];
        links.forEach(function (link) {
          var test = new RegExp(link.dataset.package);
          var asset = assets.filter(function (asset) { return test.test(asset.name); })[0];
          if (!asset) return;
          link.href = asset.browser_download_url;
          link.textContent = asset.name;
          var size = document.createElement("span");
          size.className = "muted";
          size.textContent = " " + Math.round(asset.size / 1e6) + " MB";
          link.parentNode.appendChild(size);
        });
      })
      .catch(function () {});
  }

  // The search in the manual gives the sections that have all the words, best titles first.
  function search() {
    var input = document.querySelector("input.search");
    var list = document.querySelector("ul.results");
    if (!input || !list) return;
    var index = null;
    function load() {
      if (index) return Promise.resolve(index);
      return fetch(input.dataset.index).then(function (answer) { return answer.json(); }).then(function (data) {
        index = data;
        return index;
      });
    }
    function show(query) {
      var words = query.toLowerCase().split(/\s+/).filter(Boolean);
      list.textContent = "";
      if (!words.length) return;
      load().then(function (sections) {
        var hits = sections.map(function (section) {
          var title = section.title.toLowerCase();
          var text = section.text.toLowerCase();
          var all = words.every(function (word) { return title.indexOf(word) >= 0 || text.indexOf(word) >= 0; });
          var score = words.filter(function (word) { return title.indexOf(word) >= 0; }).length;
          return { section: section, all: all, score: score };
        }).filter(function (hit) { return hit.all; });
        hits.sort(function (a, b) { return b.score - a.score; });
        if (!hits.length) {
          var none = document.createElement("li");
          none.className = "empty";
          none.textContent = "No section has these words.";
          list.appendChild(none);
          return;
        }
        hits.slice(0, 12).forEach(function (hit) {
          var item = document.createElement("li");
          var a = document.createElement("a");
          a.href = hit.section.url;
          a.textContent = hit.section.title;
          var where = document.createElement("span");
          where.className = "where";
          where.textContent = hit.section.page;
          a.appendChild(where);
          item.appendChild(a);
          list.appendChild(item);
        });
      });
    }
    input.addEventListener("input", function () { show(input.value); });
    input.addEventListener("keydown", function (event) {
      if (event.key === "Enter") {
        var first = list.querySelector("a");
        if (first) window.location.href = first.href;
      }
    });
  }

  clips();
  packages();
  search();
})();
