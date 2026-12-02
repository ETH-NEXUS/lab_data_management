<script setup lang="ts">
// Search field shown above the inventory orders table.
// It only holds the typed text; the filtering itself is in `utils/inventoryOrderSearch.ts`.
const searchText = defineModel<string>({ required: true })

const { t } = useI18n()
</script>

<template>
  <UInput
    v-model="searchText"
    :placeholder="t('inventory.orders.search.placeholder')"
    icon="i-heroicons-magnifying-glass"
    class="w-full sm:max-w-md"
  />
</template>
