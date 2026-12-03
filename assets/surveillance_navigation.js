(() => {
    const sections = ["overview", "epidemiology", "genotypes", "mutations", "user-seq"];
    let framePending = false;
    let observedNav;
    const layoutObserver = new ResizeObserver(scheduleHighlight);

    function updateCurrentSection() {
        const nav = document.getElementById("dashboard-section-nav");
        if (!nav) return;

        const visible = sections.filter(section => {
            const element = document.getElementById(`${section}-content`);
            return element && element.getClientRects().length;
        });
        const cutoff = nav.getBoundingClientRect().bottom + 32;
        const current = visible.findLast(section =>
            document.getElementById(`${section}-content`).getBoundingClientRect().top <= cutoff
        ) || visible[0];

        for (const section of sections) {
            const button = document.getElementById(`tab-${section}`);
            if (!button) continue;
            button.classList.toggle("active", section === current);
            if (section === current) button.setAttribute("aria-current", "location");
            else button.removeAttribute("aria-current");
        }
    }

    function scheduleHighlight() {
        if (framePending) return;
        framePending = true;
        requestAnimationFrame(() => {
            framePending = false;
            updateCurrentSection();
        });
    }

    function jumpTo(id) {
        const target = document.getElementById(id);
        const nav = document.getElementById("dashboard-section-nav");
        if (!target || !nav) return;

        const offset = nav.offsetHeight + 16;
        window.scrollTo({
            top: window.scrollY + target.getBoundingClientRect().top - offset,
            behavior: "instant",
        });
        target.focus({preventScroll: true});
    }

    window.addEventListener("scroll", scheduleHighlight, {passive: true});
    window.addEventListener("resize", scheduleHighlight);

    window.dash_clientside = window.dash_clientside || {};
    window.dash_clientside.surveillance = {
        navigate(_map, _epi, _geno, _mutations, _sequences, _priority, virus,
                 mutationsHidden, sequencesStyle) {
            const clicked = window.dash_clientside.callback_context.triggered_id;
            const targets = {
                "tab-overview": "overview-heading",
                "tab-epidemiology": "epidemiology-heading",
                "tab-genotypes": "genotypes-heading",
                "tab-mutations": "mutations-heading",
                "tab-user-seq": "user-seq-content",
                "btn-goto-priority-tab": "surveillance-priorities-heading",
            };
            const mutationsDisabled = virus === "HEV";
            const navigationClick = Boolean(targets[clicked]);
            const showMutations = !mutationsDisabled && (
                navigationClick ? clicked === "tab-mutations" : mutationsHidden === false
            );
            const showSequences = navigationClick
                ? clicked === "tab-user-seq"
                : sequencesStyle?.display === "block";
            const showSurveillance = !showMutations && !showSequences;
            const target = clicked === "selected-virus" && mutationsDisabled && mutationsHidden === false
                ? "overview-heading"
                : targets[clicked];

            requestAnimationFrame(() => requestAnimationFrame(() => {
                const nav = document.getElementById("dashboard-section-nav");
                if (nav && nav !== observedNav) {
                    layoutObserver.disconnect();
                    layoutObserver.observe(nav);
                    for (const section of sections) {
                        const element = document.getElementById(`${section}-content`);
                        if (element) layoutObserver.observe(element);
                    }
                    observedNav = nav;
                }
                if (target && !(clicked === "tab-mutations" && mutationsDisabled)) jumpTo(target);
                updateCurrentSection();
            }));

            return [
                !showSurveillance,
                !showSurveillance,
                !showSurveillance,
                !showMutations,
                {display: showSequences ? "block" : "none"},
                mutationsDisabled,
            ];
        },
    };
})();
