# Соответствие итогового отчёта требованиям

Отчёт на английском сохраняет структуру Progress Report: Introduction,
Mathematical formulation, Dimensional analysis, Numerical methodology,
Computational setup, Results and discussion, Conclusions, References и приложения.
Исходный progress-PDF не изменён. Учтены переданные замечания с защиты:
выбор консервативной формы объяснён через интегральный баланс и условия на
скачке, показаны альтернативные записи, а аналитические профили называются
решениями задачи Римана. Мотивация выбора последовательных запусков отделена
от отсутствующего MPI-бенчмарка именно этого solver.

| Требование / критерий | Где и чем закрыто | Статус / предел вывода |
|---|---|---|
| Mathematical formulation and physical scales — 4 балла | §§2–3: SWE, консервативная/примитивная формы, перенос давления вправо, условия на скачке, радиальный источник, единицы, Fr и аспектное отношение | Закрыто; выбор формы для shock capturing и применимость гидростатики обсуждаются |
| Numerical methodology and implementation — 4 | §4, приложение A: C++/OpenFOAM, HLL/HLLC, реконструкция, лимитеры, Euler/SSPRK2, CFL, dry treatment | Закрыто для исследованных равномерных декартовых сеток |
| Advanced simulations | §5: сгущение до 2000 ячеек в 1D и 400² в 2D, аппаратная среда, wall time, CPU-hours, peak RSS для выбранных новых запусков | Сетки и ресурсы представлены; исторические CPU/RSS не выдуманы |
| Parallel computing where appropriate | §5.2: конкурентный запуск независимых последовательных расчётов | MPI и strong/weak scaling отсутствуют и не заявляются |
| Verification and error analysis — 6 | §§5.1, 6.1–6.5: точные средние по ячейкам, log–log график, локальные и fitted порядки, независимая временная сходимость, lake at rest, регрессии | Закрыто существенно полнее progress-версии; radial self differences отделены от точных ошибок |
| Results, validation, interpretation — 4 | §6: волны/скачки, сухой фронт, контакты, геометрическое расхождение, угловые артефакты, два Clawpack-алгоритма | Есть аналитическая проверка и numerical benchmark; экспериментальной валидации нет |
| Critical discussion, conclusions, references — 2 | §§6.7, 7 и библиография: TVD/positivity, пороги, ошибки эталона, предел сгущения, ограничения и future work | Закрыто без необоснованных теорем и заявлений об осевой симметрии |
| Reproducibility and documentation — 2 | Приложения A–B, final_study/README.md, 106 шаблонов, solver, runner, analysis, data, reference arrays, SHA-256 | Комплект включён в release tag final-report-2026-12-14; build/run/analyse проверены |
| Repository reference | Introduction, References, Appendix B | Ссылка на зафиксированный release tag и команда клонирования включены в рукопись |
| Oral defense — 8 | По сообщению автора защита состоялась; переданные замечания отражены в теории | Оценка защиты определяется преподавателями |
| Extra credits | Собственный C++ solver, разбор алгоритма и контролируемые сравнения | Есть основание для рассмотрения; large-scale MPI scalability не заявляется |

## Что добавлено специально для финальной версии

1. Независимая временная сходимость SSPRK2: p ≈ 2.011; показано насыщение
   полной ошибки пространственной составляющей.
2. Новый radial benchmark 300² именно для van Leer + SSPRK2, с правильным
   пересчётом g=1 и сравнением с HLLE/MC и Roe/MC.
3. Измеренные CPU-hours и RSS, отдельные от исторического pipeline wall time.
4. Переносимый пакет, не зависящий от каталогов worker-lab.

## Публикация и дальнейшая сдача

- Финальная версия: https://github.com/Illus1onist/SWEshockCatcher/tree/final-report-2026-12-14.
- Переданные вопросы преподавателя учтены без изменения численных результатов.
- MPI-scaling и экспериментальная валидация по-прежнему не заявляются.
- Презентация и видео остаются отдельными частями сдачи.
